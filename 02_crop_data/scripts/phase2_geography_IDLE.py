"""Capstone Phase 2 geographical evidence manager. Python 3.10+, IDLE compatible.
Does not edit the original dataset, sequence files, or downloaded reports.
"""
from pathlib import Path
import csv, json, re, time, urllib.parse, urllib.request, datetime

ROOT = Path.home() / 'Downloads' / 'Capstone_Crop_Data'
INPUT_NAME = 'biosample_geography_review.csv'
HEADERS = ['crop','biosample','dataset_accession','sequence_source_type','reported_geo_loc_name',
           'reported_country','cultivar','tissue','geo_source_url','cultivation_country',
           'cultivation_evidence_quote','cultivation_evidence_url','evidence_type',
           'evidence_review_status','geographic_group','comparison_eligibility','notes']
COUNTRIES = {'USA':'United States','UNITED STATES':'United States','US':'United States'}

def read_csv(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def write_csv(path, cols, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore'); w.writeheader(); w.writerows(rows)

def locate_geo():
    options=[ROOT/'metadata'/INPUT_NAME,ROOT/'reports'/INPUT_NAME,
             Path.home()/'Downloads'/INPUT_NAME,Path.home()/'Desktop'/INPUT_NAME]
    options += sorted((ROOT/'metadata').glob('phase2_finish_*/'+INPUT_NAME),reverse=True) if (ROOT/'metadata').exists() else []
    for path in options:
        if path.is_file(): return path
    print('Cannot find',INPUT_NAME)
    print('Place a copy inside Capstone_Crop_Data/metadata/ and retry.')
    return None

def find_manifest_map():
    mapping={}
    for name, kind, key in [('assemblies.csv','GENOME_ANNOTATION','assembly_accession'),
                             ('transcript_assemblies.csv','TRANSCRIPTOME_ASSEMBLY','tsa_master')]:
        path=ROOT/'config'/name
        if not path.is_file():continue
        for r in read_csv(path):
            sample=next((r.get(k,'') for k in ['historical_biosample','biosample','BioSample','sample_accession'] if r.get(k)), '')
            accession=next((r.get(k,'') for k in [key,'assembly_accession','accession','tsa_master','transcript_accession'] if r.get(k)), '')
            if sample: mapping[sample]=(accession,kind)
    return mapping

def normalize_country(x):
    x=x.strip().split(':')[0].strip()
    return COUNTRIES.get(x.upper(),x)

def init_review():
    src=locate_geo()
    if not src:return
    target=ROOT/'metadata'/'geography_review.csv'
    existing={r['biosample']:r for r in read_csv(target)} if target.exists() else {}
    mapping=find_manifest_map()
    out=[]
    for r in read_csv(src):
        sample=r.get('resolved_biosample') or r.get('historical_biosample') or ''
        try: attrs=json.loads(r.get('other_attributes') or '{}')
        except json.JSONDecodeError: attrs={}
        def att(name): return '; '.join(attrs.get(name,[]))
        acc,typ=mapping.get(sample,('',''))
        if not acc:
            acc,typ=('','TRANSCRIPTOME_ASSEMBLY' if r['crop']=='Wheat' and sample.startswith('SAMEA') else 'UNMAPPED')
        item=dict.fromkeys(HEADERS,'')
        item.update(crop=r.get('crop',''),biosample=sample,dataset_accession=acc,
          sequence_source_type=typ,reported_geo_loc_name=r.get('geo_loc_name',''),
          reported_country=normalize_country(r.get('geo_loc_name') or r.get('country') or ''),
          cultivar=att('cultivar'),tissue=att('tissue'),geo_source_url=r.get('source_url',''),
          evidence_review_status='NEEDS_CULTIVATION_EVIDENCE',geographic_group='UNRESOLVED',
          comparison_eligibility='PENDING')
        # Preserve any manually entered decisions on reruns.
        for field in ['dataset_accession','sequence_source_type','cultivation_country','cultivation_evidence_quote',
                      'cultivation_evidence_url','evidence_type','evidence_review_status',
                      'geographic_group','comparison_eligibility','notes']:
            if sample in existing and existing[sample].get(field):item[field]=existing[sample][field]
        out.append(item)
    write_csv(target,HEADERS,out)
    print('Saved review sheet:',target,'(',len(out),'rows)')
    print('IMPORTANT: reported_geo_loc_name alone is NOT proof of growing location.')

def http_json(endpoint,params):
    url=endpoint+'?'+urllib.parse.urlencode(params)
    req=urllib.request.Request(url,headers={'User-Agent':'CapstoneResearchMetadata/1.0 (academic use)'})
    with urllib.request.urlopen(req,timeout=35) as resp:return json.load(resp)

def discover_soybean():
    """Find possible U.S.-located BioSamples; does NOT validate growing origin or assembly availability."""
    base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
    queries=['"Glycine max"[Organism] AND "United States"[All Fields]',
             '"Glycine max"[Organism] AND "USA"[All Fields]']
    ids=[]
    try:
        for q in queries:
            obj=http_json(base+'esearch.fcgi',dict(db='biosample',term=q,retmax=60,retmode='json',tool='capstone_geography_review'))
            for i in obj.get('esearchresult',{}).get('idlist',[]):
                if i not in ids:ids.append(i)
            time.sleep(.4)
    except Exception as e:
        print('Discovery query failed:',e);return
    results=[]
    # ESummary descriptions are useful leads, not proof of a growing site.
    for start in range(0,min(len(ids),100),20):
        batch=ids[start:start+20]
        try:
            obj=http_json(base+'esummary.fcgi',dict(db='biosample',id=','.join(batch),retmode='json',tool='capstone_geography_review'))
            for ident in batch:
                doc=obj.get('result',{}).get(ident,{})
                acc=doc.get('accession','')
                results.append(dict(biosample=acc,organism=doc.get('organism',''),
                    title=doc.get('title',''),reported_geography_candidate='YES_UNVERIFIED',
                    cultivation_country='',cultivation_evidence_url='',assembly_accession='',
                    cds_and_protein_available='',decision='REVIEW',
                    biosample_url='https://www.ncbi.nlm.nih.gov/biosample/'+acc if acc else '',
                    notes='Search lead only; verify growing site and linked assembly manually'))
        except Exception as e:
            print('Batch warning:',e)
        time.sleep(.4)
    out=ROOT/'metadata'/'soybean_us_candidate_leads.csv'
    cols=['biosample','organism','title','reported_geography_candidate','cultivation_country',
          'cultivation_evidence_url','assembly_accession','cds_and_protein_available',
          'decision','biosample_url','notes']
    write_csv(out,cols,results)
    print('Saved',len(results),'unverified soybean search leads:',out)
    print('WARNING: search results are not verified U.S.-grown samples and may have no assembly.')

def evaluate():
    src=ROOT/'metadata'/'geography_review.csv'
    if not src.exists():print('Run option 1 first.');return
    rows=read_csv(src);results=[]
    for r in rows:
        country=normalize_country(r.get('cultivation_country',''))
        evidence=r.get('cultivation_evidence_url','').strip()
        quote=r.get('cultivation_evidence_quote','').strip()
        approved=r.get('evidence_review_status','').strip().upper()=='CONFIRMED'
        # Require investigator-supplied actual growing country and documentary evidence.
        if approved and country and evidence and quote:
            group='US_GROWN' if country=='United States' else 'INTERNATIONAL'
            elig='ELIGIBLE_FOR_GEOGRAPHIC_COMPARISON'
        else:
            group='UNRESOLVED';elig='PENDING_EVIDENCE'
        r['geographic_group']=group;r['comparison_eligibility']=elig
        results.append(r)
    out=ROOT/'reports'/'phase2_geographic_eligibility.csv';write_csv(out,HEADERS,results)
    crops=['Peanut','Soybean','Wheat'];summary=[]
    for c in crops:
        sub=[r for r in results if r['crop'].lower()==c.lower()]
        u=sum(r['geographic_group']=='US_GROWN' for r in sub)
        g=sum(r['geographic_group']=='INTERNATIONAL' for r in sub)
        summary.append(dict(crop=c,confirmed_us_grown=u,confirmed_international=g,
            unresolved=len(sub)-u-g,at_least_one_us_grown='YES' if u>0 else 'NO',
            status='READY_FOR_PHASE3_GEO_BASELINE' if u>0 else 'MISSING_US_GROWN'))
    dest=ROOT/'reports'/'phase2_crop_coverage.csv';write_csv(dest,list(summary[0]),summary)
    print('Saved',out,'and',dest)
    for r in summary:print(r['crop'],'confirmed US-grown:',r['confirmed_us_grown'],'international:',r['confirmed_international'],'unresolved:',r['unresolved'])
    print('NOTE: CONFIRMED is user-entered and requires manual evidence review, not automated source verification.')
    print('New candidate soybean rows must be incorporated into geography_review.csv with accession mapping before evaluation.')

def main():
    print('\nCapstone Phase 2: geographic evidence review')
    print('Project:',ROOT)
    while True:
        print('\n1  Create/update geographic evidence review sheet')
        print('2  Find possible US soybean BioSample leads (internet required)')
        print('3  Assess manually documented cultivation evidence')
        print('0  Exit')
        choice=input('Choice: ').strip()
        if choice=='1':init_review()
        elif choice=='2':discover_soybean()
        elif choice=='3':evaluate()
        elif choice=='0':break
        else:print('Invalid selection.')
if __name__=='__main__':main()
