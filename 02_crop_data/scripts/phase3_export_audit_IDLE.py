"""Read-only Phase 3 protein FASTA export integrity audit. Python 3.10+, stdlib."""
from pathlib import Path
from collections import Counter
from datetime import datetime
import csv, hashlib, sqlite3, tempfile, shutil

ROOT = Path.home() / 'Downloads' / 'Capstone_Crop_Data'
AA = set('ACDEFGHIKLMNPQRSTVWYBXZJUO')  # exclude * (strict protein should lack stop)


def find_summary(root):
    reports = sorted(root.glob('reports/phase3_*/phase3_assembly_summary.csv'),
                     key=lambda p: p.stat().st_mtime, reverse=True)
    if not reports:
        reports = sorted(root.rglob('phase3_assembly_summary.csv'),
                         key=lambda p: p.stat().st_mtime, reverse=True)
    if not reports:
        raise FileNotFoundError('No phase3_assembly_summary.csv found inside project.')
    return reports[0]


def audit_fasta(path, conn):
    counts = Counter()
    sha = hashlib.sha256()
    c = conn.cursor()
    c.execute('DELETE FROM ids')
    c.execute('DELETE FROM seqhashes')
    seen_header = False
    rec_id = None
    seqhash = None
    seqlen = 0
    bad = False
    def finish():
        if rec_id is None:
            return
        counts['records'] += 1
        if seqlen == 0: counts['empty_sequences'] += 1
        if bad: counts['records_with_invalid_aa'] += 1
        digest = seqhash.hexdigest()
        try: c.execute('INSERT INTO ids VALUES (?)', (rec_id,))
        except sqlite3.IntegrityError: counts['duplicate_ids'] += 1
        try: c.execute('INSERT INTO seqhashes VALUES (?)', (digest,))
        except sqlite3.IntegrityError: counts['duplicate_sequences'] += 1
    with path.open('rb') as f:
        for raw in f:
            sha.update(raw)
            line = raw.strip()
            if not line: continue
            if line.startswith(b'>'):
                finish()
                seen_header = True
                header = line[1:].decode('utf-8', errors='replace').strip()
                rec_id = header.split()[0] if header else ''
                if not rec_id: counts['blank_ids'] += 1
                seqhash = hashlib.sha256(); seqlen = 0; bad = False
            else:
                if not seen_header:
                    counts['sequence_before_header_lines'] += 1
                    continue
                seq = line.upper().decode('ascii', errors='replace')
                seqlen += len(seq)
                if not set(seq).issubset(AA): bad = True
                seqhash.update(seq.encode('utf-8'))
    finish()
    conn.commit()
    return counts, sha.hexdigest()


def write_csv(path, rows, fields):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer=csv.DictWriter(f, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)


def main():
    root = ROOT
    print('Project:', root)
    if not root.is_dir():
        print('ERROR: project directory not found. Update ROOT in the script.'); return
    summary = find_summary(root)
    with summary.open(newline='', encoding='utf-8-sig') as f:
        expected = list(csv.DictReader(f))
    print('Source summary:', summary)
    print('Assemblies expected:', len(expected))
    print('No original data files will be changed.')
    if input('Type AUDIT to begin (Enter cancels): ').strip().upper() != 'AUDIT':
        print('Cancelled.'); return
    exportroot=root/'final_deliverables'/'phase3_strict_proteins'
    if not exportroot.is_dir():
        print('ERROR: Export folder missing:', exportroot); return
    out = root/'reports'/('phase3_export_audit_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    out.mkdir(parents=True, exist_ok=False)
    tempdb=out/'_audit_index.sqlite'
    conn=sqlite3.connect(tempdb)
    conn.execute('CREATE TABLE ids (id TEXT PRIMARY KEY)')
    conn.execute('CREATE TABLE seqhashes (hash TEXT PRIMARY KEY)')
    rows=[]
    expected_paths=set()
    try:
        for e in expected:
            crop=e['crop']; assembly=e['assembly_folder']
            path=exportroot/crop/(assembly+'_strict.faa')
            expected_paths.add(path.resolve())
            want=int(e['strict_pairs'])
            row=dict(crop=crop,assembly_folder=assembly,expected_strict_pairs=want,
                     export_path=str(path.relative_to(root)),file_exists=path.is_file(),
                     file_bytes=path.stat().st_size if path.is_file() else 0,
                     records=0,count_difference='',duplicate_ids=0,duplicate_sequences=0,
                     empty_sequences=0,records_with_invalid_aa=0,blank_ids=0,
                     sequence_before_header_lines=0,sha256='',status='')
            if not path.is_file():
                row['status']='MISSING_FILE'
            else:
                counts, hashvalue=audit_fasta(path, conn)
                row.update({k:counts[k] for k in ['records','duplicate_ids','duplicate_sequences','empty_sequences',
                      'records_with_invalid_aa','blank_ids','sequence_before_header_lines']})
                row['sha256']=hashvalue
                row['count_difference']=row['records']-want
                failures=[k for k in ['duplicate_ids','empty_sequences','records_with_invalid_aa',
                       'blank_ids','sequence_before_header_lines'] if row[k]]
                row['status']='PASS' if row['count_difference']==0 and not failures else 'REVIEW'
                # Sequence-identical records are counted, not failure; isoforms can have identical proteins.
            rows.append(row)
            print(crop, assembly, '=>',row['status'], 'records',row['records'],'expected',want)
    finally:
        conn.close()
        for p in [tempdb,Path(str(tempdb)+'-wal'),Path(str(tempdb)+'-shm')]:
            if p.exists(): p.unlink()
    extra=[str(p.relative_to(root)) for p in exportroot.rglob('*.faa') if p.resolve() not in expected_paths]
    fields=list(rows[0]) if rows else []
    write_csv(out/'phase3_export_integrity_report.csv',rows,fields)
    write_csv(out/'unexpected_export_files.csv',[{'file':p} for p in extra],['file'])
    sums=Counter(r['status'] for r in rows)
    with (out/'README_RESULTS.txt').open('w') as f:
        f.write('Source summary: '+str(summary)+'\n')
        f.write('PASS means record counts match Phase 3 and basic format/id QC passes.\n')
        f.write('Duplicate amino-acid sequences are informational, not necessarily defects.\n')
        f.write('This does not prove biological correctness, unique genes, or allergen identity.\n')
        f.write('Counts: '+str(dict(sums))+'\nExtra FASTA files: '+str(len(extra))+'\n')
    print('\nCompleted. Statuses:',dict(sums),'Extra .faa:',len(extra))
    print('Upload:',out/'phase3_export_integrity_report.csv')
    print('Also upload unexpected_export_files.csv if it contains rows.')

if __name__=='__main__':
    main()
