#!/usr/bin/env python3
"""Phase 3: disk-backed accession-aware CDS/protein concordance audit. Python 3.10+."""
from pathlib import Path
import csv, gzip, re, sqlite3, tempfile, shutil, datetime, collections, json

ROOT = Path.home() / 'Downloads' / 'Capstone_Crop_Data'
EXPORT_STRICT_MATCHED_PROTEINS = True
# Standard nuclear genetic code only. Alternate translation tables or exceptions are flagged.
CODONS = '''TTT F TTC F TTA L TTG L TCT S TCC S TCA S TCG S TAT Y TAC Y TAA * TAG * TGT C TGC C TGA * TGG W CTT L CTC L CTA L CTG L CCT P CCC P CCA P CCG P CAT H CAC H CAA Q CAG Q CGT R CGC R CGA R CGG R ATT I ATC I ATA I ATG M ACT T ACC T ACA T ACG T AAT N AAC N AAA K AAG K AGT S AGC S AGA R AGG R GTT V GTC V GTA V GTG V GCT A GCC A GCA A GCG A GAT D GAC D GAA E GAG E GGT G GGC G GGA G GGG G'''.split()
CODE = dict(zip(CODONS[::2], CODONS[1::2]))
DNA = set('ACGTNRYKMSWBDHV')
AA = set('ABCDEFGHIKLMNPQRSTVWXYZJUO*')
KEY_PATTERNS = {
    'protein_id': re.compile(r'\[protein_id=([^\]]+)\]', re.I),
    'transcript_id': re.compile(r'\[transcript_id=([^\]]+)\]', re.I),
    'locus_tag': re.compile(r'\[locus_tag=([^\]]+)\]', re.I),
}
# protein_id is strongest; locus_tag alone must be unique in both files and is lower confidence.


def fasta(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', errors='replace') as f:
        head, chunks = None, []
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith('>'):
                if head is not None: yield head, ''.join(chunks).upper()
                head, chunks = line[1:], []
            elif head is not None:
                chunks.append(''.join(line.split()))
            else:
                raise ValueError('FASTA sequence before first header')
        if head is not None: yield head, ''.join(chunks).upper()


def keys(header):
    result = {}
    for label, pattern in KEY_PATTERNS.items():
        m = pattern.search(header)
        if m: result[label] = m.group(1).strip()
    first = header.split()[0] if header.split() else ''
    if first: result['record_id'] = first
    # NCBI protein FASTA usually uses protein accession in the first token.
    if 'protein_id' not in result and re.match(r'^(?:[A-Z]{2,4}_[0-9]+|[A-Z]{3}[0-9]+)(?:\.[0-9]+)?$', first):
        result['protein_id'] = first
    return result


def translation(seq):
    return ''.join(CODE.get(seq[i:i+3], 'X') for i in range(0, len(seq), 3))


def create_db(path):
    db = sqlite3.connect(str(path))
    db.execute('PRAGMA journal_mode=OFF')
    db.execute('PRAGMA synchronous=OFF')
    db.execute('CREATE TABLE proteins (id INTEGER PRIMARY KEY, record_id TEXT, header TEXT, seq TEXT)')
    db.execute('CREATE TABLE protein_keys (kind TEXT, value TEXT, protein_id INTEGER)')
    db.execute('CREATE INDEX idx_pk ON protein_keys(kind,value)')
    return db


def build_proteins(db, path):
    records = 0
    pending_p, pending_k = [], []
    for head, seq in fasta(path):
        records += 1
        pending_p.append((records, keys(head).get('record_id', ''), head, seq))
        for kind, value in keys(head).items():
            pending_k.append((kind, value, records))
        if len(pending_p) >= 1000:
            db.executemany('INSERT INTO proteins VALUES (?,?,?,?)', pending_p)
            db.executemany('INSERT INTO protein_keys VALUES (?,?,?)', pending_k)
            pending_p.clear(); pending_k.clear()
    if pending_p:
        db.executemany('INSERT INTO proteins VALUES (?,?,?,?)', pending_p)
        db.executemany('INSERT INTO protein_keys VALUES (?,?,?)', pending_k)
    db.commit()
    return records


def identify(db, k):
    # Do not infer based on matching gene names or annotation text.
    for kind in ('protein_id', 'record_id', 'transcript_id', 'locus_tag'):
        if kind not in k: continue
        ids = [r[0] for r in db.execute('SELECT DISTINCT protein_id FROM protein_keys WHERE kind=? AND value=? LIMIT 3', (kind,k[kind]))]
        if len(ids) == 1:
            return ids[0], kind
        if len(ids) > 1:
            return None, 'AMBIGUOUS_'+kind.upper()
    return None, 'NO_SHARED_IDENTIFIER'


def write_csv(path, fields, rows):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f, fieldnames=fields, extrasaction='ignore'); w.writeheader(); w.writerows(rows)


def run(root):
    folders = sorted([p for p in (root/'processed_data').glob('*/*') if p.is_dir()])
    if not folders: raise RuntimeError('No assembly folders found beneath processed_data/Crop/AccessionFolder')
    stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    out=root/'reports'/('phase3_'+stamp)
    out.mkdir(parents=True,exist_ok=False)
    summaries=[]
    fields=['crop','assembly_folder','cds_id','protein_id','match_key','cds_length','protein_length','status','notes']
    exceptions_file=out/'cds_protein_exceptions.csv'
    with open(exceptions_file,'w',newline='',encoding='utf-8') as ef:
        ew=csv.DictWriter(ef,fieldnames=fields); ew.writeheader()
        for folder in folders:
            crop=folder.parent.name
            dna_file=folder/'CDS_DNA.fna'; pro_file=folder/'protein.faa'
            if not dna_file.exists() or not pro_file.exists():
                summaries.append(dict(crop=crop,assembly_folder=folder.name,status='MISSING_INPUT',cds_records=0,protein_records=0,exact_pairs=0,unmatched=0,ambiguous=0,translation_mismatch=0,flagged=0,matched_proteins_not_unique=0,notes='CDS or protein file missing'))
                continue
            print('Checking:', crop,folder.name,flush=True)
            counts=collections.Counter()
            tmpdb=out/('_working_'+folder.name.replace('/','_')+'.sqlite')
            db=create_db(tmpdb)
            export_dir=root/'final_deliverables'/'phase3_strict_proteins'/crop
            export_dir.mkdir(parents=True,exist_ok=True)
            dest=export_dir/(folder.name+'_strict.faa')
            export_tmp=out/('strict_'+folder.name+'.tmp')
            seen_pairs=set()
            try:
                counts['protein_records']=build_proteins(db,pro_file)
                with open(export_tmp,'w',encoding='utf-8') as good:
                    for header, seq in fasta(dna_file):
                        counts['cds_records']+=1
                        ck=keys(header)
                        rid=ck.get('record_id','')
                        pid, how=identify(db,ck)
                        notes=[]
                        if not seq: notes.append('EMPTY_CDS')
                        if set(seq)-DNA: notes.append('INVALID_CDS_ALPHABET')
                        if len(seq)%3: notes.append('NON_TRIPLET_LENGTH')
                        if seq[:3]!='ATG': notes.append('NON_ATG_START')
                        if re.search(r'\[(?:transl_except|exception|pseudo|partial)=',header,re.I): notes.append('ANNOTATION_EXCEPTION_OR_PARTIAL')
                        if re.search(r'\[transl_table=([^\]]+)\]',header,re.I):
                            m=re.search(r'\[transl_table=([^\]]+)\]',header,re.I)
                            if m and m.group(1)!='1': notes.append('NONSTANDARD_GENETIC_CODE')
                        aa=translation(seq) if len(seq)%3==0 and not (set(seq)-set('ACGT')) else ''
                        if not aa: notes.append('TRANSLATION_NOT_EVALUABLE')
                        elif '*' in aa[:-1]: notes.append('INTERNAL_STOP')
                        if aa and not aa.endswith('*'): notes.append('NO_TERMINAL_STOP')
                        status=''
                        protein_id=''
                        pseq=''
                        if pid is None:
                            status='AMBIGUOUS_ID' if how.startswith('AMBIGUOUS') else 'UNMATCHED_ID'
                        else:
                            prow=db.execute('SELECT record_id,seq FROM proteins WHERE id=?',(pid,)).fetchone()
                            protein_id,pseq=prow
                            # A protein may match multiple isoform CDS rows; count distinct pairs separately.
                            if (pid,seq) in seen_pairs:
                                notes.append('REPEATED_CDS_PROTEIN_PAIR')
                            seen_pairs.add((pid,seq))
                            if not aa:
                                status='NOT_TRANSLATABLE_STANDARD'
                            elif aa.rstrip('*') == pseq.rstrip('*'):
                                status='EXACT_TRANSLATION'
                            elif aa and pseq and aa[1:].rstrip('*')==pseq[1:].rstrip('*') and pseq[0]=='M':
                                status='INITIATOR_DIFFERENCE_REVIEW'
                            else:
                                status='TRANSLATION_MISMATCH'
                        counts[status]+=1
                        strict=(status=='EXACT_TRANSLATION' and not notes and how in ('protein_id','record_id'))
                        if strict:
                            counts['strict_pairs']+=1
                            if EXPORT_STRICT_MATCHED_PROTEINS:
                                good.write('>'+protein_id+'|'+folder.name+'|'+rid+'\n')
                                for j in range(0,len(pseq),80): good.write(pseq[j:j+80]+'\n')
                        else:
                            counts['flagged']+=1
                            ew.writerow(dict(crop=crop,assembly_folder=folder.name,cds_id=rid,protein_id=protein_id,match_key=how,cds_length=len(seq),protein_length=len(pseq),status=status,notes=';'.join(notes)))
                        if counts['cds_records']%25000==0: print('  CDS:',counts['cds_records'],flush=True)
                if EXPORT_STRICT_MATCHED_PROTEINS:
                    # Atomically publish validated candidate set after entire assembly succeeds.
                    shutil.move(str(export_tmp),str(dest))
                elif export_tmp.exists(): export_tmp.unlink()
                summaries.append(dict(crop=crop,assembly_folder=folder.name,status='COMPLETED',cds_records=counts['cds_records'],protein_records=counts['protein_records'],exact_pairs=counts['EXACT_TRANSLATION'],strict_pairs=counts['strict_pairs'],unmatched=counts['UNMATCHED_ID'],ambiguous=counts['AMBIGUOUS_ID'],translation_mismatch=counts['TRANSLATION_MISMATCH'],initiator_review=counts['INITIATOR_DIFFERENCE_REVIEW'],not_translatable=counts['NOT_TRANSLATABLE_STANDARD'],flagged=counts['flagged'],notes='Strict export is screening subset, NOT final allergen hit list'))
            except Exception as exc:
                summaries.append(dict(crop=crop,assembly_folder=folder.name,status='ERROR',cds_records=counts['cds_records'],protein_records=counts['protein_records'],notes=str(exc)))
                print('Error:',repr(exc))
                if export_tmp.exists(): export_tmp.unlink()
            finally:
                db.close()
                if tmpdb.exists(): tmpdb.unlink()
    summary_fields=['crop','assembly_folder','status','cds_records','protein_records','exact_pairs','strict_pairs','unmatched','ambiguous','translation_mismatch','initiator_review','not_translatable','flagged','notes']
    write_csv(out/'phase3_assembly_summary.csv',summary_fields,summaries)
    with open(out/'README_RESULTS.txt','w') as f:
        f.write('Phase 3 screening results. EXACT_TRANSLATION uses standard nuclear code only.\n')
        f.write('Identifier matching uses explicit protein_id, exact FASTA record IDs, transcript_id, or unique locus_tag.\n')
        f.write('Ambiguous IDs and translation exceptions are not auto-approved. GFF3 exon phase and special translation annotations are not fully incorporated.\n')
        f.write('Strict protein export is a conservative subset; do not interpret as the full proteome or allergen hit set.\n')
        f.write('Geographic origin not validated; Phase 2 geography remains separately unresolved.\n')
        f.write('Review exceptions for missing IDs; zero exact pairs can indicate header format mismatch rather than biological mismatch.\n')
    print('\nDone. Review:',out)
    return out

if __name__=='__main__':
    print('PHASE 3 — CDS/protein validation')
    print('Project:',ROOT)
    print('No original FASTAs will be modified. Strict-matched proteins are a screening subset.')
    if input('Type RUN to start (Enter cancels): ').strip()=='RUN':
        run(ROOT)
    else:
        print('Cancelled.')
