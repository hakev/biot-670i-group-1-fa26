#!/usr/bin/env python3
"""Capstone closeout: IDLE-friendly, read-only audits plus optional bounded NCBI probe.
Python 3.10+ standard library. Does not modify existing files or classify geo origin as proved.
"""
import csv, gzip, json, os, re, shutil, subprocess, zipfile
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter, defaultdict

ROOT = Path.home() / 'Downloads' / 'Capstone_Crop_Data'
OLD = Path.home() / 'Downloads' / 'Capstone_Crop_Data_OLD'
SOYBEAN_ACCESSIONS = ['GCA_051903145.1','GCA_051903165.1','GCA_051903185.1','GCA_051903735.1','GCA_051903125.1','GCA_041295245.1']
MAX_PROBES = 2        # deliberate small limit; downloads are always opt-in
MAX_ZIP_MB = 1200     # safety guard, not an estimate of package size


def read_csv(p):
    if p is None or not p.is_file(): return []
    with p.open(newline='', encoding='utf-8-sig') as f: return list(csv.DictReader(f))

def write_csv(p, fields, rows):
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)

def latest_named(name):
    matches = [p for p in ROOT.rglob(name) if p.is_file()]
    return max(matches,key=lambda p:p.stat().st_mtime) if matches else None

def fasta_records(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path,'rt',encoding='utf-8',errors='replace') as f:
        header=None; pieces=[]
        for line in f:
            line=line.strip()
            if not line: continue
            if line.startswith('>'):
                if header is not None: yield header,''.join(pieces)
                header=line[1:];pieces=[]
            elif header is None: raise ValueError('sequence before first FASTA header')
            else: pieces.append(line.upper())
        if header is not None: yield header,''.join(pieces)

def scan_fasta(path,kind):
    stats=Counter(); sizes=[]; examples=[]
    alphabet=set('ACGTUNRYKMSWBDHV-.') if kind in ('cds','rna','transcript') else set('ABCDEFGHIKLMNPQRSTVWXYZ*UO-.')
    try:
        for head,seq in fasta_records(path):
            stats['records']+=1; stats['residues']+=len(seq)
            if not seq: stats['empty']+=1
            if set(seq)-alphabet: stats['bad_char_records']+=1
            if kind=='cds':
                clean=seq.rstrip('N')
                if len(seq)%3: stats['nontriplet']+=1
                if not seq.startswith('ATG'): stats['nonATG_start']+=1
                if len(seq)>=3 and seq[-3:] not in ('TAA','TAG','TGA'):stats['no_terminal_stop']+=1
                if len(seq)%3==0 and len(seq)>=6:
                    # Standard genetic code only; internal stop check is a QC flag, not exclusion
                    if any(seq[i:i+3] in ('TAA','TGA','TAG') for i in range(0,len(seq)-3,3)):
                        stats['internal_stop']+=1
                if re.search(r'partial|<|>',head,re.I):stats['partial_header']+=1
            if kind=='protein':
                if '*' in seq[:-1]:stats['internal_stop_symbol']+=1
            if stats['records']==1:stats['min_len']=len(seq);stats['max_len']=len(seq)
            else:
                stats['min_len']=min(stats['min_len'],len(seq));stats['max_len']=max(stats['max_len'],len(seq))
    except Exception as e:
        stats['error']=str(e)
    return stats

def stem_crop(path):
    s=str(path)
    return next((crop for crop in ('Peanut','Soybean','Wheat') if f'/{crop}/' in s),'Unknown')

def kind_of(path):
    n=path.name.lower()
    if n=='cds_dna.fna':return 'cds'
    if n=='protein.faa':return 'protein'
    if n=='annotated_rna.fna':return 'rna'
    if n.endswith('.fasta.gz') and '/transcript_fasta/' in str(path):return 'transcript'
    return None

def find_sequences():
    out=[]
    base=ROOT/'processed_data'
    if base.exists():out += [p for p in base.rglob('*') if p.is_file() and kind_of(p)]
    base=ROOT/'raw_data/transcript_fasta'
    if base.exists():out += [p for p in base.rglob('*.fasta.gz') if p.is_file()]
    return sorted(set(out))

def geography(out):
    src=latest_named('biosample_geography_review.csv')
    # Phase 2 outputs may be present in project metadata, but not copied into new rebuild kit.
    review=latest_named('geography_review.csv')
    base=read_csv(src) if src else []
    recorded={r.get('historical_biosample',''):r for r in read_csv(review)}
    rows=[]
    for r in base:
        bios=r.get('resolved_biosample') or r.get('historical_biosample','')
        existing=recorded.get(bios,{})
        cult=(existing.get('cultivation_country') or '').strip()
        evidence=(existing.get('cultivation_evidence_url') or '').strip()
        status=(existing.get('evidence_review_status') or '').strip()
        # Never automatically promote generic geo_loc_name into confirmed cultivation.
        accepted=bool(cult and evidence and status.upper()=='CONFIRMED')
        rows.append({'crop':r.get('crop',''), 'biosample':bios,
                     'reported_geo':r.get('geo_loc_name') or r.get('country',''),
                     'cultivation_country':cult,'evidence_url':evidence,
                     'manual_review_status':status,
                     'provisional_group':('REVIEWED_US_GROWN' if cult.lower() in ('usa','united states','united states of america') else 'REVIEWED_INTERNATIONAL') if accepted else 'UNRESOLVED',
                     'note':'Human evidence acceptance; check source applies to sample' if accepted else 'Geo field is not cultivation proof'})
    write_csv(out/'geographic_evidence_queue.csv',list(rows[0]) if rows else ['crop','biosample','reported_geo','cultivation_country','evidence_url','manual_review_status','provisional_group','note'],rows)
    return rows

def soybean(out):
    source=latest_named('soybean_annotation_triage_fixed.csv') or latest_named('soybean_genome_candidates_live.csv')
    rows=read_csv(source) if source else []
    byacc={r.get('assembly_accession',''):r for r in rows}
    result=[]
    for a in SOYBEAN_ACCESSIONS:
        r=byacc.get(a,{})
        result.append({'assembly_accession':a,'historical_biosample':r.get('historical_biosample',''),
        'reported_geo':r.get('reported_geo',''),'cultivation_evidence':'UNRESOLVED',
        'annotation_metadata':r.get('annotation_status','NOT_CHECKED'),
        'cds_protein_availability':r.get('cds_protein_availability','NOT_TESTED'),
        'selection_status':'CANDIDATE_NOT_CONFIRMED',
        'next_check':'Probe CDS+protein package only if associated cultivation evidence is verified',
        'ncbi_link':f'https://www.ncbi.nlm.nih.gov/datasets/genome/{a}/'})
    write_csv(out/'soybean_candidate_decisions.csv',list(result[0]),result)
    return result

def audit(out):
    seqfiles=find_sequences(); quality=[]; paired=defaultdict(dict)
    for i,p in enumerate(seqfiles,1):
        k=kind_of(p); print(f'[{i}/{len(seqfiles)}] {p.name} — {stem_crop(p)}',flush=True)
        stats=scan_fasta(p,k)
        try: rel=str(p.relative_to(ROOT))
        except ValueError: rel=str(p)
        row={'crop':stem_crop(p),'kind':k,'path':rel,'bytes':p.stat().st_size,
             'records':stats['records'],'min_length':stats['min_len'],'max_length':stats['max_len'],
             'invalid_records':stats['bad_char_records'],'empty_records':stats['empty'],
             'cds_nontriplet':stats['nontriplet'],'cds_internal_stops':stats['internal_stop'],
             'cds_no_terminal_stop':stats['no_terminal_stop'],
             'cds_nonATG_start':stats['nonATG_start'],
             'protein_internal_stop_symbols':stats['internal_stop_symbol'],
             'error':stats.get('error','')}
        quality.append(row)
        if k in ('cds','protein'):
            paired[str(p.parent)][k]=row
    fields=['crop','kind','path','bytes','records','min_length','max_length','invalid_records','empty_records','cds_nontriplet','cds_internal_stops','cds_no_terminal_stop','cds_nonATG_start','protein_internal_stop_symbols','error']
    write_csv(out/'sequence_qc_v2.csv',fields,quality)
    pairrows=[]
    for folder, kinds in sorted(paired.items()):
        cds=kinds.get('cds'); prot=kinds.get('protein')
        pairrows.append({'crop':stem_crop(Path(folder)),'dataset_folder':str(Path(folder).relative_to(ROOT)),
                         'cds_count':cds['records'] if cds else '',
                         'protein_count':prot['records'] if prot else '',
                         'count_difference':int(cds['records'])-int(prot['records']) if cds and prot else '',
                         'note':'Count difference alone does not establish missing protein mappings'})
    write_csv(out/'cds_protein_count_comparison.csv', ['crop','dataset_folder','cds_count','protein_count','count_difference','note'],pairrows)
    return quality

def cli():
    for x in (ROOT/'tools/datasets',OLD/'tools/datasets',shutil.which('datasets')):
        if x and Path(x).is_file() and os.access(x,os.X_OK):return str(x)
    return None

def metadata_probe(out):
    exe=cli(); results=[]
    for a in SOYBEAN_ACCESSIONS:
        row={'assembly_accession':a,'status':'NO_CLI','ncbi_assembly':'','ncbi_biosample':'','annotation_evidence':'','error':''}
        if exe:
            try:
                proc=subprocess.run([exe,'summary','genome','accession',a],capture_output=True,text=True,timeout=120)
                if proc.returncode:raise RuntimeError(proc.stderr[:250])
                doc=json.loads(proc.stdout); reports=doc.get('reports',[])
                if not reports:row['status']='NO_REPORT'
                else:
                    rep=reports[0]; info=rep.get('assemblyInfo') or {}
                    row.update(status='REPORTED',ncbi_assembly=rep.get('accession',''),
                               ncbi_biosample=rep.get('assemblyInfo',{}).get('biosample',{}).get('accession','') if isinstance(info.get('biosample'),dict) else str(info.get('biosample','')),
                               annotation_evidence=json.dumps(rep.get('annotationInfo') or {},ensure_ascii=False)[:1800])
                (out/f'{a}_datasets_summary.json').write_text(proc.stdout,encoding='utf-8')
            except Exception as e:row.update(status='ERROR',error=str(e))
        results.append(row)
    write_csv(out/'soybean_live_assembly_summary.csv',list(results[0]),results)
    return results

def download_probe(out,accession):
    if accession not in SOYBEAN_ACCESSIONS:raise ValueError('Accession not in candidate allowlist')
    exe=cli()
    if not exe:print('NCBI datasets CLI unavailable.');return
    dest=ROOT/'raw_data'/'soybean_probes'; dest.mkdir(parents=True,exist_ok=True)
    zip_path=dest/(accession+'.zip')
    if zip_path.exists():
        print('Existing probe ZIP will not be overwritten:',zip_path)
    else:
        print('Downloading CDS and protein files for',accession)
        args=[exe,'download','genome','accession',accession,'--include','cds,protein','--filename',str(zip_path),'--no-progressbar']
        p=subprocess.run(args,capture_output=True,text=True,timeout=1800)
        if p.returncode:
            print('Download unsuccessful:',p.stderr[-800:]);return
    if zip_path.stat().st_size>MAX_ZIP_MB*1024*1024:
        print('Archive exceeds review limit; inspecting only ZIP metadata.')
    try:
        with zipfile.ZipFile(zip_path) as z:
            bad=z.testzip(); names=z.namelist(); kinds={'cds':[],'protein':[]}
            for n in names:
                lower=n.lower()
                if lower.endswith('_cds_from_genomic.fna'):kinds['cds'].append(n)
                if lower.endswith('_protein.faa'):kinds['protein'].append(n)
            write_csv(out/'soybean_probe_contents.csv',['accession','zip_path','zip_integrity','cds_members','protein_members','interpretation'],[{
                'accession':accession,'zip_path':str(zip_path),'zip_integrity':'OK' if bad is None else f'BAD:{bad}',
                'cds_members':' | '.join(kinds['cds']),'protein_members':' | '.join(kinds['protein']),
                'interpretation':'BOTH_PRESENT' if all(kinds.values()) else 'MISSING_CDS_OR_PROTEIN'}])
            print('Probe result: CDS',len(kinds['cds']),'protein',len(kinds['protein']))
    except Exception as e: print('ZIP validation error:',e)

def main():
    if not ROOT.is_dir():raise SystemExit(f'Project not found: {ROOT}')
    out=ROOT/'reports'/('closeout_'+datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S'))
    out.mkdir(parents=True,exist_ok=True)
    print('Project:',ROOT,'\nReports:',out)
    mode=input('Type AUDIT for local QC and reports (default), LIVE for NCBI summaries too: ').strip().upper()
    geo=geography(out); soy=soybean(out); qc=audit(out)
    if mode=='LIVE': metadata_probe(out)
    counts=defaultdict(Counter)
    for r in qc:counts[r['crop']][r['kind']]+=1
    cover=[]
    for crop in ('Peanut','Soybean','Wheat'):
        related=[x for x in geo if x['crop']==crop]
        confirmed=[x for x in related if x['provisional_group']=='REVIEWED_US_GROWN']
        cover.append({'crop':crop,'CDS_FASTAs':counts[crop]['cds'],'protein_FASTAs':counts[crop]['protein'],
                      'annotated_RNA_FASTAs':counts[crop]['rna'],'transcript_FASTAs':counts[crop]['transcript'],
                      'reviewed_US_grown_samples':len(confirmed),'US_minimum_met':'YES' if confirmed else 'NO',
                      'caution':'Only manually supported cultivation evidence counts; dataset availability alone is insufficient'})
    write_csv(out/'crop_coverage_gate.csv',list(cover[0]),cover)
    (out/'README_RESULTS.txt').write_text('Automated QC is a screening stage, not a proof of biological completeness.\n'
    'Internal stops use standard genetic code and assume unspliced in-frame CDS; exceptions and annotation phase require review.\n'
    'ATG and terminal stop expectations are flags, not exclusion rules.\n'
    'CDS/protein record counts are not gene-ID correspondence tests.\n'
    'Geographic group is unresolved unless explicitly reviewed with supporting evidence; submitted geo_loc_name does not prove cultivation.\n'
    'Six new soybean candidates remain unconfirmed; download probe is optional and does not automatically add an assembly.\n',encoding='utf-8')
    count=Counter(r['provisional_group'] for r in geo)
    print('\nEvidence status:',dict(count))
    print('QC files processed:',len(qc))
    print('Unresolved geographic evidence is NOT classified as US grown.')
    print('Outputs saved:',out)
    if mode=='LIVE':
        print('Optional limited CDS/protein probe. This downloads a ZIP into raw_data/soybean_probes.')
        a=input('Enter one of the six soybean assembly accessions to probe, or press Enter to skip: ').strip()
        if a:
            ans=input(f'Confirm DOWNLOAD of {a}? Type DOWNLOAD: ').strip()
            if ans=='DOWNLOAD': download_probe(out,a)
    print('Completed. No existing dataset files modified.')

if __name__=='__main__':main()
