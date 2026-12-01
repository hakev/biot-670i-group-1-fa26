#!/usr/bin/env python3
"""Capstone crop data rebuild. Python 3.10+, standard library only.
Run in IDLE (F5) for interactive menu or Terminal with command argument.
Original project is read-only. Never automatically removes data.
"""
import csv, gzip, hashlib, json, os, re, shutil, subprocess, sys, zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError

HOME = Path.home()
ROOT = HOME / 'Downloads' / 'Capstone_Crop_Data'
OLD = HOME / 'Downloads' / 'Capstone_Crop_Data_OLD'
CROPS = {
 'Peanut': [('GCF_003086295.3','SAMN08051159'),('GCA_003713155.1','SAMN09628890'),('GCA_004170445.1','SAMN10345426'),('GCA_047302255.1','SAMN24474488'),('GCA_041383265.1','SAMN41074428')],
 'Soybean': [('GCA_014282035.1','SAMN12622414'),('GCA_014282085.1','SAMN12622416'),('GCA_014282095.1','SAMN12622417'),('GCA_014282145.1','SAMN12622418'),('GCA_012273815.2','SAMN13940037'),('GCA_020497155.1','SAMN14791524')],
 'Wheat': [('GCA_002220415.3','SAMN07284949'),('GCF_018294505.1','SAMN16451473'),('GCA_040256815.2','SAMN40044627')]
}
TSA = {'Peanut':[('SAMN02028137','GAIG01000000'),('SAMN02570118','GATE01000000'),('SAMN03764410','GDDN01000000'),('SAMN07515716','GGBX01000000')],
 'Wheat':[('SAMEA113609829','HCEC01000000'),('SAMEA115837056','HCED01000000'),('SAMN03224222','GBZP01000000'),('SAMN17080343','GIXT01000000'),('SAMN18041795','GJAR01000000')]}
FIELDS = ['crop','assembly_accession','historical_biosample','status','notes']
SEQ_NAMES = {'cds':'CDS_DNA.fna','protein':'protein.faa','rna':'annotated_RNA.fna','gff3':'annotation_GFF3.gff3','genome':'genomic_DNA.fna'}
EXTENSIONS = {'.fna','.faa','.fasta','.fa','.ffn','.gff3'}

def stamp(): return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
def log(message): print(message, flush=True)
def write_csv(path, fields, rows):
 path.parent.mkdir(parents=True, exist_ok=True)
 with path.open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
def read_csv(path):
 with path.open(newline='',encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def sha256(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def safe_copy(src,dst):
 if not src.is_file():return 'source_missing'
 dst.parent.mkdir(parents=True,exist_ok=True)
 if dst.exists():return 'identical' if src.stat().st_size==dst.stat().st_size and sha256(src)==sha256(dst) else 'DESTINATION_CONFLICT'
 shutil.copy2(src,dst);return 'copied'
def folders():
 for p in ['config','scripts','references','raw_data/ncbi_zip','raw_data/transcript_fasta','processed_data','metadata','reports','final_deliverables','logs']:
  (ROOT/p).mkdir(parents=True,exist_ok=True)
def init():
 if ROOT.exists() and ROOT.resolve()==OLD.resolve():raise ValueError('Old and new paths must differ')
 folders()
 cfg=ROOT/'config/assemblies.csv'
 if not cfg.exists():write_csv(cfg,FIELDS,[{'crop':c,'assembly_accession':a,'historical_biosample':s,'status':'UNVERIFIED','notes':'From previous local inventory; validate source metadata'} for c,v in CROPS.items() for a,s in v])
 t=ROOT/'config/transcript_assemblies.csv'
 if not t.exists():write_csv(t,['crop','historical_biosample','tsa_master','status'],[{'crop':c,'historical_biosample':s,'tsa_master':a,'status':'UNVERIFIED'} for c,v in TSA.items() for s,a in v])
 info=ROOT/'README.md'
 if not info.exists():info.write_text('Capstone crop data rebuild. Run capstone.py in IDLE. Original project never modified.\nAssembly/BioSample associations and transcript sources require verification.\n',encoding='utf-8')
 log(f'Initialized {ROOT}')
def recover():
 init()
 if not OLD.exists():log(f'Old folder not found: {OLD}. Edit OLD at top of script.');return
 paths=[]
 for src in (OLD/'references').glob('*'):
  if src.is_file():paths.append((src,ROOT/'references'/src.name))
 for src in (OLD/'downloads').glob('*.zip'):
  if re.fullmatch(r'GC[AF]_\d+\.\d+\.zip',src.name):paths.append((src,ROOT/'raw_data/ncbi_zip'/src.name))
 for src in (OLD/'rna_assembled').rglob('*.fasta.gz'):
  rel=src.relative_to(OLD/'rna_assembled'); paths.append((src,ROOT/'raw_data/transcript_fasta'/rel))
 # Known discovery outputs retained as historical evidence only, not presented as verified metadata.
 for name in ['candidate_assemblies.csv','sequence_manifest.csv','soybean_TSA_linked_biosamples.csv','soybean_TSA_master_audit.csv','soybean_US_BioSamples.csv']:
  for src in [OLD/name,OLD/'reports'/name,OLD/'reports/candidates'/name,OLD/'reports/metadata'/name]:
   if src.is_file():paths.append((src,ROOT/'metadata/historical'/name));break
 counts=Counter()
 for src,dst in paths:
  outcome=safe_copy(src,dst);counts[outcome]+=1;log(f'{outcome:20} {src.name}')
 log(f'Historical recovery: {dict(counts)}; originals unchanged.')
def dataset_bin():
 options=[ROOT/'tools/datasets',OLD/'tools/datasets',shutil.which('datasets')]
 for p in options:
  if p and Path(p).is_file() and os.access(p,os.X_OK):return str(p)
 return None

def acquire():
 init(); exe=dataset_bin()
 if not exe:
  log('NCBI datasets CLI not found. Install it or copy executable to Capstone_Crop_Data/tools/datasets.');return
 rows=read_csv(ROOT/'config/assemblies.csv')
 for r in rows:
  acc=r['assembly_accession']; dest=ROOT/'raw_data/ncbi_zip'/f'{acc}.zip'
  if dest.exists():
   try:
    with zipfile.ZipFile(dest) as z:
     corrupt=z.testzip()
     if corrupt:log(f'INVALID ZIP {acc}: {corrupt}; move it aside manually before retrying');continue
    log(f'SKIP verified ZIP {acc}');continue
   except (OSError,zipfile.BadZipFile) as e:
    log(f'INVALID ZIP {acc}: {e}; move it aside manually');continue
  temp=dest.with_suffix('.partial.zip')
  if temp.exists():log(f'PARTIAL file found for {acc}; move aside manually: {temp}');continue
  cmd=[exe,'download','genome','accession',acc,'--include','cds,protein,rna,gff3','--filename',str(temp)]
  log('Downloading '+acc)
  try:
   res=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=1800,check=False)
   if res.returncode!=0:log(f'DOWNLOAD ERROR {acc}: {res.stderr[-900:]}');continue
   with zipfile.ZipFile(temp) as z:
    if z.testzip() is not None:raise ValueError('Corrupted entry in ZIP')
   temp.replace(dest);log('Saved '+str(dest))
  except (OSError,zipfile.BadZipFile,ValueError,subprocess.TimeoutExpired) as e:log(f'DOWNLOAD ERROR {acc}: {e}; temporary file retained')

def extract():
 init(); rows=[]
 for r in read_csv(ROOT/'config/assemblies.csv'):
  acc=r['assembly_accession'];crop=r['crop'];biosample=r['historical_biosample']
  zpath=ROOT/'raw_data/ncbi_zip'/f'{acc}.zip';out=ROOT/'processed_data'/crop/f'{biosample}__{acc}'
  if not zpath.exists():rows.append({'crop':crop,'accession':acc,'status':'ZIP_MISSING','source':''});continue
  try:
   with zipfile.ZipFile(zpath) as z:
    if z.testzip():raise ValueError('Archive checksum failed')
    names=z.namelist()
    for kind,dest_name in SEQ_NAMES.items():
     suffix={'cds':'cds_from_genomic.fna','protein':'protein.faa','rna':'rna.fna','gff3':'genomic.gff','genome':'genomic.fna'}[kind]
     # NCBI datasets standard file names. Do not assume every requested file is supplied.
     matches=[n for n in names if n.startswith('ncbi_dataset/data/'+acc+'/') and n.endswith(suffix) and not n.endswith('/')]
     if kind=='genome':continue  # not requested by default
     if not matches:
      rows.append({'crop':crop,'accession':acc,'type':kind,'status':'NOT_IN_PACKAGE','source':''});continue
     if len(matches)>1:
      rows.append({'crop':crop,'accession':acc,'type':kind,'status':'MULTIPLE_MATCHES','source':';'.join(matches)});continue
     member=matches[0]; target=out/dest_name
     if target.exists():
      rows.append({'crop':crop,'accession':acc,'type':kind,'status':'EXISTS_UNCHANGED','source':member});continue
     out.mkdir(parents=True,exist_ok=True)
     with z.open(member) as i, target.open('wb') as o:shutil.copyfileobj(i,o,1024*1024)
     rows.append({'crop':crop,'accession':acc,'type':kind,'status':'EXTRACTED','source':member})
    # Preserve the package's reports, which are needed to verify source metadata.
    for n in names:
     if n.endswith(('assembly_data_report.jsonl','dataset_catalog.json')) and n.startswith('ncbi_dataset/'):
      target=ROOT/'metadata/ncbi_package'/acc/Path(n).name
      if not target.exists():
       target.parent.mkdir(parents=True,exist_ok=True)
       with z.open(n) as i,target.open('wb') as o:shutil.copyfileobj(i,o)
  except (OSError,zipfile.BadZipFile,ValueError) as e:rows.append({'crop':crop,'accession':acc,'status':'ZIP_ERROR','source':str(e)})
 write_csv(ROOT/'reports/extraction_status.csv',['crop','accession','type','status','source'],rows)
 log('Extraction report: reports/extraction_status.csv')

def inspect_fasta(path,kind):
 opener=gzip.open if path.suffix=='.gz' else open
 count=0;total=0;minlen=None;maxlen=0;bad=0;not3=0;empty=0;partial_headers=0;seq_len=0;in_record=False;header='';error=''
 def finish():
  nonlocal count,total,minlen,maxlen,bad,not3,empty,partial_headers,seq_len
  if not in_record:return
  count+=1;total+=seq_len;minlen=seq_len if minlen is None else min(minlen,seq_len);maxlen=max(maxlen,seq_len)
  if seq_len==0:empty+=1
  if kind=='cds' and seq_len%3:not3+=1
  if kind=='cds' and re.search(r'partial|incomplete',header,re.I):partial_headers+=1
 try:
  with opener(path,'rt',encoding='utf-8',errors='replace') as f:
   for line in f:
    if line.startswith('>'):
     finish();in_record=True;header=line[1:].strip();seq_len=0
    else:
     seq=line.strip()
     if not seq:continue
     if not in_record:bad+=1;continue
     seq_len+=len(seq)
     alphabet='ACGTUNRYKMSWBDHV.-' if kind!='protein' else 'ABCDEFGHIKLMNPQRSTVWXYZUO*.-'
     bad+=sum(ch not in alphabet for ch in seq.upper())
   finish()
 except (OSError,EOFError,UnicodeError) as e:error=str(e)
 return {'records':count,'bases_or_residues':total,'min_length':minlen if minlen is not None else '', 'max_length':maxlen,'invalid_chars':bad,'empty_records':empty,'cds_nondivisible_by_3':not3 if kind=='cds' else '', 'header_suggests_partial':partial_headers if kind=='cds' else '', 'read_error':error}

def validate():
 init();rows=[]
 files=list((ROOT/'processed_data').rglob('*'))+list((ROOT/'raw_data/transcript_fasta').rglob('*.fasta.gz'))
 for p in sorted(files):
  if not p.is_file():continue
  if p.suffix not in ['.fna','.faa','.gz']:continue
  kind='cds' if p.name=='CDS_DNA.fna' else 'protein' if p.suffix=='.faa' else 'rna'
  if p.name=='genomic_DNA.fna':kind='genome'
  stats=inspect_fasta(p,kind)
  row={'file':str(p.relative_to(ROOT)),'type':kind,'bytes':p.stat().st_size,'sha256':sha256(p)};row.update(stats);rows.append(row)
  log(f'{p.name}: {stats["records"]} records, invalid={stats["invalid_chars"]}, error={stats["read_error"]}')
 write_csv(ROOT/'reports/sequence_quality_report.csv',['file','type','bytes','sha256','records','bases_or_residues','min_length','max_length','invalid_chars','empty_records','cds_nondivisible_by_3','header_suggests_partial','read_error'],rows)
 log('Validation report: reports/sequence_quality_report.csv')

def report():
 init();assemblies=read_csv(ROOT/'config/assemblies.csv');qcpath=ROOT/'reports/sequence_quality_report.csv';qcs=read_csv(qcpath) if qcpath.exists() else []
 byfile={r['file']:r for r in qcs};rows=[]; coverage=[]
 for r in assemblies:
  crop=r['crop'];acc=r['assembly_accession'];sample=r['historical_biosample'];folder=ROOT/'processed_data'/crop/f'{sample}__{acc}'
  available=[]
  for typ,name in SEQ_NAMES.items():
   p=folder/name; rel=str(p.relative_to(ROOT));q=byfile.get(rel,{})
   if p.is_file():available.append(typ)
   rows.append({'crop':crop,'assembly_accession':acc,'historical_biosample':sample,'sequence_type':typ,'path':rel if p.exists() else '', 'file_present':p.is_file(),'fasta_records':q.get('records',''),'qc_error':q.get('read_error',''),'metadata_status':'NOT_VERIFIED_WITH_NCBI','source':'NCBI Datasets local package'})
  coverage.append({'crop':crop,'accession':acc,'sample':sample,'available_types':';'.join(available),'missing_types':';'.join(t for t in SEQ_NAMES if t not in available),'review':'Confirm BioSample and organism from package metadata'})
 for r in read_csv(ROOT/'config/transcript_assemblies.csv'):
  c=r['crop'];s=r['historical_biosample'];a=r['tsa_master'];directory=ROOT/'raw_data/transcript_fasta'/c/s
  paths=list(directory.glob('*.fasta.gz')) if directory.exists() else []
  for p in paths:
   rel=str(p.relative_to(ROOT)); q=byfile.get(rel,{})
   rows.append({'crop':c,'assembly_accession':a,'historical_biosample':s,'sequence_type':'assembled_transcript','path':rel,'file_present':True,'fasta_records':q.get('records',''),'qc_error':q.get('read_error',''),'metadata_status':'NOT_VERIFIED_WITH_ENA','source':'ENA transcript FASTA historical local copy'})
  if not paths:coverage.append({'crop':c,'accession':a,'sample':s,'available_types':'','missing_types':'assembled_transcript','review':'Locate/verify source before downloading'})
 fields=['crop','assembly_accession','historical_biosample','sequence_type','path','file_present','fasta_records','qc_error','metadata_status','source']
 write_csv(ROOT/'final_deliverables/master_dataset_manifest.csv',fields,rows)
 write_csv(ROOT/'final_deliverables/dataset_coverage_summary.csv',['crop','accession','sample','available_types','missing_types','review'],coverage)
 readme=ROOT/'final_deliverables/README_Final_Dataset.md'
 readme.write_text(f'''# Capstone crop sequence handoff\n\nGenerated: {stamp()}\n\n## Dataset files\n- `master_dataset_manifest.csv`: file-level inventory; historical BioSample associations are **not verified**.\n- `dataset_coverage_summary.csv`: detected file types and missing categories.\n- `../reports/sequence_quality_report.csv`: FASTA integrity and basic length checks.\n- `../reports/extraction_status.csv`: NCBl package extraction results.\n\n## Important limitations\n- Genome assembly CDS and protein annotations are **not independent biological samples**.\n- Annotated RNA and transcriptome assembled RNA have different origins.\n- A CDS length not divisible by 3 is a QC flag, not proof of an error; check annotation coordinates, partialness, exceptions and stop codons.\n- This pipeline does not perform translation concordance or allergen similarity screening.\n- Geographic metadata is not inferred or invented. Verify assembly/BioSample associations and geographic fields with primary records.\n- Missing `rna.fna` in NCBI packages is not replaced with raw FASTQ; RNA-seq reads require a different workflow.\n- **Do not claim final validation** until accession metadata and biological relevance have been manually reviewed.\n''',encoding='utf-8')
 log(f'Final handoff files written to {ROOT/"final_deliverables"}')

def verify():
 from metadata_verification import verify_metadata
 verify_metadata(ROOT, OLD)

def run(cmd):
 actions={'init':init,'recover':recover,'download':acquire,'extract':extract,'validate':validate,'report':report,'verify':verify}
 if cmd=='all':
  for action in [init,recover,acquire,extract,validate,report]:action()
 elif cmd in actions:actions[cmd]()
 else:raise ValueError('Unknown command: '+cmd)

def main():
 if len(sys.argv)>1 and sys.argv[1] in ('init','recover','download','extract','validate','report','verify','all'):
  run(sys.argv[1]);return
 while True:
  print('\nCapstone rebuild | project:',ROOT)
  print('1 Init folders/manifest\n2 Recover from old backup\n3 Download missing NCBI ZIPs\n4 Extract NCBI packages\n5 Validate FASTAs\n6 Create handoff reports\n7 Run all stages\n8 Verify accession metadata (Phase 2)\n0 Exit')
  choice=input('Choose: ').strip()
  if choice=='0':break
  command={'1':'init','2':'recover','3':'download','4':'extract','5':'validate','6':'report','7':'all','8':'verify'}.get(choice)
  if command:
   if command in ('download','all') and input('Downloads may be large. Type DOWNLOAD to proceed: ').strip()!='DOWNLOAD':continue
   try:run(command)
   except Exception as exc:log(f'ERROR: {type(exc).__name__}: {exc}')
  else:log('Invalid choice')
if __name__=='__main__':main()
