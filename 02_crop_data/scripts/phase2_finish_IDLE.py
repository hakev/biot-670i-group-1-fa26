"""Phase 2B/2C: verify ENA TSA masters and NCBI BioSample geography.
Python 3.10+, standard library; open in IDLE and press F5.
READS config manifests; WRITES ONLY metadata/phase2_finish_<UTC timestamp>.
"""
import csv, json, re, time, urllib.parse, urllib.request, urllib.error
import xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path.home() / 'Downloads' / 'Capstone_Crop_Data'
EMAIL = ''  # OPTIONAL: set your email address for NCBI usage identification
EXPECTED = {'Peanut': ('arachis hypogaea','arachis'), 'Soybean': ('glycine max',), 'Wheat': ('triticum aestivum','triticum')}
BIO_RE = re.compile(r'\b(?:SAMN|SAMEA|SAMD)\d+\b', re.I)
PROJECT_RE = re.compile(r'\b(?:PRJNA|PRJEB|PRJDB)\d+\b', re.I)


def stamp(): return datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')
def read_csv(p):
    with p.open(newline='', encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def write_csv(p, rows, cols):
    with p.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(rows)

def fetch(url, out_path, max_bytes=2_000_000):
    req=urllib.request.Request(url, headers={'User-Agent': ('CapstoneResearchMetadata/1.0 '+EMAIL).strip(), 'Accept': 'text/plain, application/xml, application/json'})
    error=''
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=35) as r: data=r.read(max_bytes+1)
            if len(data)>max_bytes: return '', 'RESPONSE_TOO_LARGE'
            out_path.write_bytes(data)
            return data.decode('utf-8-sig',errors='replace'), ''
        except urllib.error.HTTPError as e:
            error=f'HTTP_{e.code}'
            if e.code in (400,404): break
        except (urllib.error.URLError, TimeoutError, OSError) as e: error=str(e)[:160]
        time.sleep(attempt+1)
    return '',error

def ena_master(crop, acc, expected_sample, evidence):
    url='https://www.ebi.ac.uk/ena/browser/api/embl/'+urllib.parse.quote(acc,safe='')
    raw,err=fetch(url,evidence/(acc+'_ENA_EMBL.txt'))
    rec={'crop':crop,'tsa_master':acc,'historical_biosample':expected_sample,'source_url':url,'accession_in_record':'','organism':'','biosample_xrefs':'','project_xrefs':'','sample_assessment':'','organism_assessment':'','status':'','error':err}
    if err:
        rec.update(status='NOT_VERIFIED',sample_assessment='NO_EVIDENCE',organism_assessment='NO_EVIDENCE');return rec
    # EMBL master flat file, no XML parser. AC / OS / DR lines are informative.
    ac=' '.join(line[5:].strip() for line in raw.splitlines() if line.startswith('AC   '))
    organism=' '.join(line[5:].strip() for line in raw.splitlines() if line.startswith('OS   '))
    # DR cross-references and other flatfile lines may contain BioSample mentions.
    xref_lines=[line for line in raw.splitlines() if line.startswith(('DR   ','DBLINK','PR   '))]
    sample_hits=sorted(set(x.upper() for x in BIO_RE.findall('\n'.join(xref_lines))))
    project_hits=sorted(set(x.upper() for x in PROJECT_RE.findall(raw)))
    # Prefix matching guards against version suffixes in AC fields, but exact master token required.
    tokens=[x.strip().rstrip('.') for x in re.split(r'[;\s]+',ac) if x.strip()]
    exact=acc.upper() in [x.upper() for x in tokens]
    org_match=any(v in organism.lower() for v in EXPECTED.get(crop,())) if organism else False
    if sample_hits:
        sample_assessment='MATCH' if expected_sample.upper() in sample_hits else 'MISMATCH_REVIEW'
    else: sample_assessment='NOT_EXPOSED'
    if not exact: status='REVIEW_ACCESSION'
    elif organism and not org_match: status='REVIEW_ORGANISM'
    elif sample_assessment=='MISMATCH_REVIEW': status='REVIEW_SAMPLE_LINK'
    elif organism and org_match and sample_assessment=='MATCH': status='LINKS_MATCH_REVIEW_PROVENANCE'
    else: status='PARTIAL_REVIEW'
    rec.update(accession_in_record='YES' if exact else 'NO',organism=organism,biosample_xrefs=';'.join(sample_hits),project_xrefs=';'.join(project_hits),sample_assessment=sample_assessment,organism_assessment=('MATCH' if org_match else 'MISSING_OR_MISMATCH'),status=status)
    return rec

def ncbi_sample(crop, sample, evidence):
    params={'db':'biosample','term':sample+'[Accession]','retmode':'json','retmax':'10','tool':'capstone_metadata_audit'}
    if EMAIL:params['email']=EMAIL
    search='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(params)
    rec={'crop':crop,'historical_biosample':sample,'resolved_biosample':'','organism':'','geo_loc_name':'','country':'','lat_lon':'','isolation_source':'','collection_date':'','other_attributes':'','status':'','source_url':search,'error':''}
    raw,err=fetch(search,evidence/(sample+'_esearch.json'))
    if err:rec.update(status='QUERY_FAILED',error=err);return rec
    try: ids=json.loads(raw).get('esearchresult',{}).get('idlist',[])
    except ValueError:rec.update(status='PARSE_ERROR',error='Invalid ESearch JSON');return rec
    if not ids:rec.update(status='NOT_FOUND');return rec
    # Multiple search hits are not accepted as proof of a unique match.
    if len(ids)>1:rec.update(status='MULTIPLE_SEARCH_HITS',error=';'.join(ids));return rec
    params={'db':'biosample','id':ids[0],'retmode':'xml','tool':'capstone_metadata_audit'}
    if EMAIL:params['email']=EMAIL
    detail='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(params)
    rec['source_url']=detail
    raw,err=fetch(detail,evidence/(sample+'_BioSample.xml'),max_bytes=5_000_000)
    if err:rec.update(status='QUERY_FAILED',error=err);return rec
    try: tree=ET.fromstring(raw)
    except ET.ParseError as e:rec.update(status='PARSE_ERROR',error=str(e));return rec
    matches=[node for node in tree.iter('BioSample') if node.attrib.get('accession','').upper()==sample.upper()]
    if len(matches)!=1:rec.update(status='ACCESSION_MISMATCH',error=f'{len(matches)} matching BioSample nodes');return rec
    node=matches[0]; org=node.find('./Description/Organism')
    organism=(org.attrib.get('taxonomy_name','') if org is not None else '')
    attrs={}
    for a in node.findall('.//Attributes/Attribute'):
        name=(a.get('harmonized_name') or a.get('attribute_name') or '').strip().lower().replace(' ','_')
        if name:attrs.setdefault(name,[]).append((a.text or '').strip())
    def first(*names):
        for n in names:
            if attrs.get(n):return '; '.join(x for x in attrs[n] if x)
        return ''
    geo=first('geo_loc_name','geographic_location','geographic_location_(country_and/or_sea)','geographic_location_(country_and/or_sea,region)')
    country=first('country')
    rec.update(resolved_biosample=sample,organism=organism,geo_loc_name=geo,country=country,
        lat_lon=first('lat_lon','latitude_and_longitude'),isolation_source=first('isolation_source'),
        collection_date=first('collection_date'),other_attributes=json.dumps(attrs,ensure_ascii=False,sort_keys=True))
    if organism and not any(v in organism.lower() for v in EXPECTED.get(crop,())):rec['status']='ORGANISM_MISMATCH'
    elif geo or country:rec['status']='BIO_SAMPLE_MATCH_GEO_REPORTED_REVIEW'
    else:rec['status']='BIO_SAMPLE_MATCH_GEO_NOT_REPORTED'
    return rec

def main():
    config=ROOT/'config'
    ass=config/'assemblies.csv';tsa=config/'transcript_assemblies.csv'
    if not (ass.is_file() and tsa.is_file()):
        print('Missing manifests. Expected:',ass,'and',tsa,sep='\n');return
    assemblies=read_csv(ass); transcripts=read_csv(tsa)
    print('Project:',ROOT)
    print('Targets:',len(assemblies),'assemblies and',len(transcripts),'TSA masters.')
    print('No FASTA, ZIP, config, or existing reports will be modified.')
    answer=input('Enter VERIFY to contact ENA/NCBI and create new reports: ').strip()
    if answer!='VERIFY':print('Cancelled.');return
    target=ROOT/'metadata'/('phase2_finish_'+stamp());target.mkdir(parents=True,exist_ok=False)
    evidence=target/'evidence';evidence.mkdir()
    trows=[];srows=[]
    for item in transcripts:
        crop=item['crop'];acc=item['tsa_master'];sample=item['historical_biosample']
        print('ENA TSA:',acc,flush=True)
        trows.append(ena_master(crop,acc,sample,evidence));time.sleep(.4)
    unique={}
    for r in assemblies+transcripts:
        s=r['historical_biosample'];unique.setdefault(s,r['crop'])
    for sample,crop in unique.items():
        print('NCBI BioSample:',sample,flush=True)
        srows.append(ncbi_sample(crop,sample,evidence));time.sleep(.45)
    write_csv(target/'transcript_metadata_recheck.csv',trows,['crop','tsa_master','historical_biosample','source_url','accession_in_record','organism','biosample_xrefs','project_xrefs','sample_assessment','organism_assessment','status','error'])
    write_csv(target/'biosample_geography_review.csv',srows,['crop','historical_biosample','resolved_biosample','organism','geo_loc_name','country','lat_lon','isolation_source','collection_date','other_attributes','status','source_url','error'])
    summary=[]
    for kind,rows in [('transcripts',trows),('biosamples',srows)]:
        for status in sorted(set(x['status'] for x in rows)):
            summary.append({'group':kind,'status':status,'count':sum(x['status']==status for x in rows)})
    write_csv(target/'phase2_review_summary.csv',summary,['group','status','count'])
    (target/'README.txt').write_text('ACCESSION VERIFICATION IS NOT SAMPLE ELIGIBILITY.\nTSA flatfile xrefs are association evidence, not proof of unique sample origin.\nBioSample geo fields are submitted metadata, not independently proven geographic origin.\nBlank geo fields remain unresolved. Do not infer geography from submitter addresses.\nAll source responses in evidence/; no sequence files changed.\n',encoding='utf-8')
    print('\nFinished. Reports saved in:',target)
    for x in summary:print(x['group'],x['status'],x['count'])
    print('Upload transcript_metadata_recheck.csv, biosample_geography_review.csv, phase2_review_summary.csv.')

if __name__=='__main__':main()
