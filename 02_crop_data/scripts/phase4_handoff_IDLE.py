#!/usr/bin/env python3
"""Capstone Phase 4: reference QC, per-assembly BLASTP, traceable team handoff.
Read-only biological inputs; stdlib Python 3.10+, NCBI BLAST+ needed for RUN.
"""
from pathlib import Path
import csv, hashlib, json, os, re, shutil, subprocess, sys, time
from datetime import datetime, timezone

from paths import REFERENCE_FASTA, ROOT, display_path
# Upper limit for target hits per query per assembly; exploratory sensitivity tradeoff.
MAX_TARGET_SEQS = 5000
EVALUE = '1e-5'
THREADS = 4
ALLOWED_AA = set('ACDEFGHIKLMNPQRSTVWYBXZJUO')
FIELDS = ['query_id','subject_id','percent_identity','alignment_length','query_length',
          'subject_length','qstart','qend','sstart','send','evalue','bitscore','qcovhsp']
# BLAST's own -outfmt codes for FIELDS, in the same order.
BLAST_FIELDS = ['qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart',
                'send','evalue','bitscore','qcovhsp']

def writecsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f, fieldnames=fields, extrasaction='ignore'); w.writeheader()
        for row in rows: w.writerow(row)

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()

def records(path):
    name=None; desc=''; parts=[]
    with path.open(encoding='utf-8',errors='replace') as f:
        for ln, line in enumerate(f,1):
            line=line.strip()
            if not line: continue
            if line.startswith('>'):
                if name is not None: yield name,desc,''.join(parts)
                desc=line[1:].strip(); name=desc.split()[0] if desc else ''; parts=[]
            elif name is None: raise ValueError(f'Sequence before first header at line {ln}: {path}')
            else: parts.append(re.sub(r'\s+','',line).upper())
    if name is not None: yield name,desc,''.join(parts)

def reference_audit(ref, out):
    if not ref.exists(): raise FileNotFoundError(f'Required curated protein FASTA missing: {ref}')
    rows=[]; seen=set(); issues=[]
    for sid,desc,seq in records(ref):
        invalid=''.join(sorted(set(seq)-ALLOWED_AA-{'*'}))
        problems=[]
        if not sid: problems.append('BLANK_ID')
        if sid in seen: problems.append('DUPLICATE_ID')
        if not seq: problems.append('EMPTY_SEQUENCE')
        if invalid: problems.append('INVALID_RESIDUES:'+invalid)
        if '*' in seq: problems.append('STOP_SYMBOL_PRESENT')
        seen.add(sid)
        rows.append(dict(query_id=sid,description=desc,length=len(seq),issues=';'.join(problems),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest()))
        if problems: issues.append(sid)
    writecsv(out/'allergen_reference_audit.csv',rows,['query_id','description','length','issues','sequence_sha256'])
    if not rows or issues: raise ValueError('Reference FASTA has missing/duplicate/invalid records. Inspect allergen_reference_audit.csv before BLAST.')
    return len(rows)

def find_exports():
    export=ROOT/'final_deliverables'/'phase3_strict_proteins'
    if not export.is_dir(): raise FileNotFoundError(f'Missing Phase 3 exports: {export}')
    paths=sorted(export.rglob('*.faa'))
    if not paths: raise FileNotFoundError('No Phase 3 .faa exports found')
    return paths

def latest_named(name):
    matches=sorted(ROOT.rglob(name),key=lambda p:p.stat().st_mtime,reverse=True)
    return matches[0] if matches else None

def checksum_export_manifest(out, paths):
    old=latest_named('phase3_export_integrity_report.csv')
    baseline={}
    if old:
        with old.open(newline='',encoding='utf-8-sig') as f:
            for x in csv.DictReader(f):baseline[x.get('export_path','')]=x
    lines=[]
    for p in paths:
        rel=p.relative_to(ROOT).as_posix()
        oldentry=baseline.get(rel,{})
        digest=sha(p)
        verify=('MATCH' if digest==oldentry.get('sha256') else 'MISMATCH' if oldentry.get('sha256') else 'BASELINE_NOT_FOUND')
        assembly=p.stem.removesuffix('_strict')
        lines.append(dict(crop=p.parent.name,assembly_folder=assembly,export_path=rel,bytes=p.stat().st_size,
                          sha256=digest,phase3_sha256_status=verify,
                          expected_records=oldentry.get('expected_strict_pairs',''),phase3_status=oldentry.get('status','')))
    writecsv(out/'protein_export_provenance.csv',lines,list(lines[0]))
    # A changed file is a hard blocker, but a missing historical report is an explicit warning.
    if any(r['phase3_sha256_status']=='MISMATCH' or (r['phase3_status'] and r['phase3_status']!='PASS') for r in lines):
        raise ValueError('At least one export checksum changed or Phase 3 status is not PASS. See protein_export_provenance.csv')
    return lines

def metadata_status(out):
    source=latest_named('geographic_evidence_queue.csv')
    if source:
        with source.open(newline='',encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
    else: rows=[]
    summary=[]
    for crop in ('Peanut','Soybean','Wheat'):
        entries=[r for r in rows if r.get('crop','').lower()==crop.lower()]
        confirmed=[r for r in entries if r.get('provisional_group')=='US_GROWN' and r.get('evidence_url')]
        summary.append(dict(crop=crop,biosamples_in_queue=len(entries),us_grown_evidence_linked=len(confirmed),
                            geo_comparison_ready='YES' if confirmed else 'NO',
                            note='Geo classifications must be verified as CULTIVATION locations; absence of evidence is not proof of non-US origin'))
    writecsv(out/'geographic_readiness.csv',summary,list(summary[0]))
    return summary

def locate_binary(name):
    candidates=[shutil.which(name),str(ROOT/'tools'/name),
                '/usr/local/ncbi/blast/bin/'+name,'/opt/homebrew/bin/'+name,
                '/usr/local/bin/'+name]
    for x in candidates:
        if x and Path(x).is_file() and os.access(x,os.X_OK):return x
    return None

def command(args, log):
    with log.open('a', encoding='utf-8') as f:
        f.write('COMMAND: '+json.dumps(args)+'\n');f.flush()
        r=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=False)
        f.write('RETURN_CODE: '+str(r.returncode)+'\n')
    if r.returncode: raise RuntimeError(f'Command failed (exit {r.returncode}); inspect {log}')

def blast_search(out, refs, exports, blastp, makeblastdb):
    blast_dir=out/'blast'; blast_dir.mkdir(exist_ok=True)
    summary=[]
    raw_fields=FIELDS
    combined=out/'blast_hits_combined.csv'
    combined_file=combined.open('w', newline='', encoding='utf-8')
    combined_writer=csv.DictWriter(combined_file,fieldnames=['crop','assembly_folder','export_path']+FIELDS)
    combined_writer.writeheader()
    for item in exports:
        p=ROOT/item['export_path']; crop=item['crop']; assembly=item['assembly_folder']
        folder=blast_dir/crop/assembly; folder.mkdir(parents=True,exist_ok=True)
        db=folder/'proteins_db'; raw=folder/'hits.tsv'; log=folder/'commands.log'
        status='COMPLETED'; hits=0; message=''
        try:
            if not raw.exists():
                command([makeblastdb,'-in',str(p),'-dbtype','prot','-out',str(db)],log)
                command([blastp,'-query',str(refs),'-db',str(db),'-evalue',EVALUE,
                         '-max_target_seqs',str(MAX_TARGET_SEQS),'-num_threads',str(THREADS),
                         '-outfmt','6 '+' '.join(BLAST_FIELDS),'-out',str(raw)],log)
            with raw.open(encoding='utf-8') as f:
                for line in f:
                    parts=line.rstrip('\n').split('\t')
                    if not line.strip(): continue
                    if len(parts)!=len(raw_fields): raise ValueError('Unexpected BLAST output field count')
                    rec=dict(zip(raw_fields,parts));rec.update(crop=crop,assembly_folder=assembly,export_path=item['export_path'])
                    combined_writer.writerow(rec); hits+=1
        except Exception as e:
            status='ERROR';message=str(e)
        summary.append(dict(crop=crop,assembly_folder=assembly,status=status,hsp_rows=hits,error=message,raw_hits_path=raw.relative_to(ROOT).as_posix()))
        print(f'{crop} {assembly}: {status}, {hits} hit rows')
    combined_file.close()
    writecsv(out/'blast_run_status.csv',summary,['crop','assembly_folder','status','hsp_rows','error','raw_hits_path'])
    return summary

def handoff_readme(out, reference_count, exports, geo, blast_status, ref):
    complete=blast_status is not None and all(x['status']=='COMPLETED' for x in blast_status)
    geo_ok=all(r['geo_comparison_ready']=='YES' for r in geo)
    content=f'''# Capstone Phase 4 — Team Handoff\n\nGenerated (UTC): {datetime.now(timezone.utc).isoformat()}\n\n## Status\n- Original allergen protein reference: `{display_path(ref)}` ({reference_count} FASTA records; sequence provenance/allergen identity must be scientifically reviewed).\n- Phase 3 strict exported proteomes: {len(exports)} per-assembly FASTAs; original Phase 3 inputs remain unchanged.\n- BLASTP completed for all assemblies: {complete}.\n- U.S.-grown vs international comparison scientifically ready: {geo_ok}. **Do not make geographic comparisons or claims until cultivation origin is supported.**\n\n## Files and interpretation\n- `allergen_reference_audit.csv`: reference IDs, descriptions, checksum of residues, and basic QC. Original reference records may require external validation against authoritative allergen databases.\n- `protein_export_provenance.csv`: paths and SHA-256 of strict protein FASTAs, compared with Phase 3 integrity report when found.\n- `geographic_readiness.csv`: unresolved U.S.-cultivation evidence is a blocker for geographic conclusions.\n- `blast_run_status.csv`, `blast_hits_combined.csv`: present when BLAST run is requested. A row is a local sequence similarity alignment, NOT an allergen identification, measured allergenic potency, or food safety finding. A lack of hits is not proof of absence.\n- `blast/<Crop>/<Assembly>/hits.tsv`: raw BLASTP output, one record per HSP.\n- `file_index.csv`: paths, sizes and checksums for compact output and essential source assets.\n\n## Reproducibility\nBLAST+ search: E-value {EVALUE}, maximum targets per query per assembly {MAX_TARGET_SEQS}, threads {THREADS}, BLASTP default remaining settings. Subject database is each strict Phase 3 protein FASTA. Query is `{display_path(ref)}`. `qcovhsp` is per-HSP query coverage; BLAST outputs include possible multiple HSPs per query/subject. Because `-max_target_seqs` caps results, this is an exploratory screen, not an exhaustive whole-proteome absence test.\n\n## Limitations and open decisions\n1. Crop cultivation locations remain insufficiently documented for the U.S.-grown cohort; BioSample geography is not always a cultivation location.\n2. International and U.S. cohorts must be comparable in biological sampling, growth context, cultivar, and source assay.\n3. Phase 3 exports are conservative exact-translation subsets; review original unfiltered protein FASTAs as a sensitivity comparison because authentic allergens may be absent from strict subsets.\n4. Allergen similarity does not prove clinical allergenicity; domain-specific thresholds and qualified review are required.\n5. Preliminary records are not independent biological replicates; do not infer geographic effects from assembly counts.\n6. Original reference annotation, allergen naming, and alignment threshold policies require agreement from the research team.\n\n## How to reproduce\nRun `phase4_handoff_IDLE.py` in IDLE, select PREPARE to audit, or RUN to additionally execute BLASTP if NCBI BLAST+ is installed. The program writes an independent timestamped output directory and does not rewrite original FASTA content.\n'''
    (out/'README_TEAM_HANDOFF.md').write_text(content,encoding='utf-8')

def file_index(out, refs, exports):
    targets=[refs]+[ROOT/x['export_path'] for x in exports]
    targets += [p for p in out.rglob('*') if p.is_file() and p.name!='file_index.csv' and 'proteins_db' not in p.name]
    rows=[]
    for p in targets:
        if p.exists():
            rows.append(dict(path=display_path(p),bytes=p.stat().st_size,sha256=sha(p)))
    writecsv(out/'file_index.csv',rows,['path','bytes','sha256'])

def main():
    print('PHASE 4 — ALLERGEN SCREENING AND TEAM HANDOFF')
    print('Project:',ROOT)
    print('PREPARE = audit references/exports + create handoff; RUN = also execute BLASTP')
    mode=input('Type PREPARE or RUN (Enter cancels): ').strip().upper()
    if mode not in ('PREPARE','RUN'):return
    if not ROOT.is_dir(): raise FileNotFoundError(ROOT)
    ref=REFERENCE_FASTA
    exports=find_exports()
    out=ROOT/'final_deliverables'/('phase4_handoff_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    out.mkdir(parents=True,exist_ok=False)
    print('Creating:',out)
    refcount=reference_audit(ref,out)
    export_rows=checksum_export_manifest(out,exports)
    geo=metadata_status(out)
    blast_status=None
    if mode=='RUN':
        blastp=locate_binary('blastp'); makeblastdb=locate_binary('makeblastdb')
        if not blastp or not makeblastdb:
            (out/'blast_setup_required.txt').write_text('BLAST+ blastp and/or makeblastdb executable not found. Install NCBI BLAST+, ensure executables are on PATH, then rerun with RUN. No BLAST results generated.\n',encoding='utf-8')
            print('BLAST+ missing: preparation completed, screening not run.')
        else:
            blast_status=blast_search(out,ref,export_rows,blastp,makeblastdb)
    handoff_readme(out,refcount,export_rows,geo,blast_status,ref)
    file_index(out,ref,export_rows)
    print('DONE. Handoff folder:',out)
    print('Reference sequences:',refcount,'| Phase 3 exports:',len(export_rows))
    print('Cultivation geography is still provisional. No geographic comparisons performed.')

if __name__=='__main__':
    try:main()
    except Exception as e:
        print('ERROR:',type(e).__name__,str(e))
        raise
