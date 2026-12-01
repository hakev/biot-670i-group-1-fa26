"""Phase 2: conservative accession metadata reconciliation (Python 3.10+, stdlib)."""
import csv
import json
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

EXPECTED = {'Peanut': ('arachis',), 'Soybean': ('glycine max',), 'Wheat': ('triticum',)}
BIOSAMPLE = re.compile(r'\b(?:SAM[NED]\d+)\b', re.I)


def _save_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def _read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def _get(obj, *keys):
    for key in keys:
        if not isinstance(obj, dict):
            return ''
        obj = obj.get(key, '')
    return obj if obj is not None else ''


def _biosample_acc(data):
    """Only explicit BioSample accession fields; never infer from folder name."""
    candidates = [
        _get(data, 'assemblyInfo', 'biosample', 'accession'),
        _get(data, 'assemblyInfo', 'biosample', 'sampleAccession'),
        _get(data, 'assembly_info', 'biosample', 'accession'),
        _get(data, 'assemblyInfo', 'biosampleAccession'),
        _get(data, 'assembly_info', 'biosample_accession'),
    ]
    for candidate in candidates:
        if isinstance(candidate, str) and BIOSAMPLE.fullmatch(candidate.strip()):
            return candidate.strip().upper()
    return ''


def _organism(data):
    for val in [_get(data, 'organism', 'organismName'),
                _get(data, 'organism', 'organism_name'),
                _get(data, 'assemblyInfo', 'biosample', 'description', 'organism', 'organismName'),
                _get(data, 'assembly_info', 'biosample', 'description', 'organism', 'organism_name')]:
        if isinstance(val, str) and val.strip():
            return val.strip()
    return ''


def _source_json(assembly, cli, cache):
    """Use live NCBI CLI; if unsuccessful use archival package metadata as offline evidence."""
    if cli:
        try:
            result = subprocess.run([cli, 'summary', 'genome', 'accession', assembly],
                                    capture_output=True, text=True, timeout=90)
            if result.returncode == 0 and result.stdout.strip():
                payload = json.loads(result.stdout)
                reports = payload.get('reports', [])
                match = next((x for x in reports if x.get('accession') == assembly), None)
                if match:
                    return match, 'NCBI_LIVE', '', result.stdout
                return {}, 'NCBI_LIVE', 'ACCESSION_NOT_IN_RESPONSE', result.stdout
            failure = (result.stderr or 'No output')[-250:]
        except (OSError, subprocess.TimeoutExpired, ValueError) as exc:
            failure = str(exc)
    else:
        failure = 'NCBI datasets executable unavailable'
    report = cache / assembly / 'assembly_data_report.jsonl'
    if report.exists():
        try:
            for line in report.read_text(encoding='utf-8').splitlines():
                if line.strip():
                    obj = json.loads(line)
                    if obj.get('accession') == assembly:
                        return obj, 'NCBI_PACKAGE_CACHE', failure, line
            return {}, 'NCBI_PACKAGE_CACHE', 'No matching accession in cached report; ' + failure, ''
        except (OSError, ValueError) as exc:
            return {}, 'NONE', 'Cache parse error: ' + str(exc), ''
    return {}, 'NONE', failure, ''


def _get_ena_xml(accession):
    url = 'https://www.ebi.ac.uk/ena/browser/api/xml/' + urllib.parse.quote(accession, safe='')
    request = urllib.request.Request(url, headers={'User-Agent': 'CapstoneMetadataAudit/1.0 (educational research)'})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=25) as response:
                raw = response.read(3_000_001)
            if len(raw) > 3_000_000:
                return '', 'RESPONSE_TOO_LARGE', url
            return raw.decode('utf-8'), '', url
        except urllib.error.HTTPError as exc:
            if exc.code in (404, 400):
                return '', 'HTTP_' + str(exc.code), url
            error = 'HTTP_' + str(exc.code)
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            error = str(exc)
        if attempt < 2:
            time.sleep(1 + attempt)
    return '', error, url


def _parse_ena(xml):
    root = ET.fromstring(xml)
    # ENA browser XML may be INSDSeq, EMBL-style, or a wrapper. Prefer explicit taxon fields.
    organism = ''
    for tag in ['INSDSeq_organism', 'organism', 'ORGANISM']:
        node = next((n for n in root.iter() if n.tag.split('}')[-1] == tag and (n.text or '').strip()), None)
        if node is not None:
            organism = node.text.strip()
            break
    # Only report unambiguous BioSample accessions in explicit XML attributes/text.
    # Presence anywhere is evidence of a link, but not guaranteed to be the originating sample.
    hits = sorted(set(BIOSAMPLE.findall(xml.upper())))
    return organism, hits


def _organism_state(crop, organism):
    if not organism:
        return 'UNKNOWN'
    value = organism.casefold()
    return 'MATCH' if any(x in value for x in EXPECTED.get(crop, ())) else 'MISMATCH'


def _find_cli(root, old):
    import os
    import shutil
    for candidate in (root / 'tools/datasets', old / 'tools/datasets', shutil.which('datasets')):
        if candidate and Path(candidate).is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    return ''


def verify_metadata(root, old):
    """Never edits source data or overwrites earlier verification outputs."""
    configs = root / 'config'
    assemblies_file = configs / 'assemblies.csv'
    tsa_file = configs / 'transcript_assemblies.csv'
    if not assemblies_file.is_file() or not tsa_file.is_file():
        raise FileNotFoundError('Run menu option 1 (Init) first: config CSVs are missing.')
    stamp = datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')
    work = root / 'metadata' / ('verification_' + stamp)
    work.mkdir(parents=True, exist_ok=False)
    cli = _find_cli(root, old)
    print('NCBI CLI:', cli or 'not found (cached NCBI reports only)')
    genome_rows, tsa_rows = [], []
    for item in _read_csv(assemblies_file):
        crop = item['crop']; accession = item['assembly_accession'].strip()
        historical = item['historical_biosample'].strip().upper()
        print('NCBI:', accession, flush=True)
        data, source, error, raw = _source_json(accession, cli, root / 'metadata/ncbi_package')
        if raw:
            (work / (accession + '.ncbi.json')).write_text(raw, encoding='utf-8')
        found_acc = data.get('accession', '') if isinstance(data, dict) else ''
        found_sample = _biosample_acc(data)
        org = _organism(data)
        org_state = _organism_state(crop, org)
        sample_state = 'MATCH' if found_sample and found_sample == historical else ('MISMATCH' if found_sample else 'UNKNOWN')
        if not data:
            state = 'NOT_VERIFIED'
        elif found_acc != accession or org_state == 'MISMATCH' or sample_state == 'MISMATCH':
            state = 'REVIEW_MISMATCH'
        elif org_state == 'MATCH' and sample_state == 'MATCH':
            state = 'VERIFIED_LIVE' if source == 'NCBI_LIVE' else 'MATCHED_CACHED_METADATA'
        else:
            state = 'PARTIAL_REVIEW'
        genome_rows.append(dict(crop=crop, accession=accession, historical_biosample=historical,
                                ncbi_accession=found_acc, ncbi_biosample=found_sample,
                                ncbi_organism=org, biosample_comparison=sample_state,
                                organism_comparison=org_state, status=state, source=source,
                                error=error, checked_utc=stamp))
    for item in _read_csv(tsa_file):
        crop = item['crop']; accession = item['tsa_master'].strip()
        historical = item['historical_biosample'].strip().upper()
        print('ENA:', accession, flush=True)
        xml, error, url = _get_ena_xml(accession)
        if xml:
            (work / (accession + '.ena.xml')).write_text(xml, encoding='utf-8')
        try:
            org, samples = _parse_ena(xml) if xml else ('', [])
        except ET.ParseError as exc:
            org, samples = '', []
            error = 'XML_PARSE_ERROR: ' + str(exc)
        org_state = _organism_state(crop, org)
        # Presence of sample in an XML document is only a tentative association.
        sample_state = 'MENTIONED_REVIEW' if historical in samples else ('DIFFERENT_SAMPLES_REVIEW' if samples else 'NOT_EXPOSED')
        if not xml or error:
            state = 'NOT_VERIFIED'
        elif org_state == 'MISMATCH':
            state = 'REVIEW_MISMATCH'
        else:
            state = 'MANUAL_REVIEW_REQUIRED'
        tsa_rows.append(dict(crop=crop, tsa_master=accession, historical_biosample=historical,
                             ena_organism=org, organism_comparison=org_state,
                             biosamples_in_xml=';'.join(samples), biosample_comparison=sample_state,
                             status=state, source=url, error=error, checked_utc=stamp))
        time.sleep(0.2)
    _save_csv(work / 'assembly_metadata_verification.csv',
              ['crop','accession','historical_biosample','ncbi_accession','ncbi_biosample',
               'ncbi_organism','biosample_comparison','organism_comparison','status',
               'source','error','checked_utc'], genome_rows)
    _save_csv(work / 'transcript_metadata_verification.csv',
              ['crop','tsa_master','historical_biosample','ena_organism','organism_comparison',
               'biosamples_in_xml','biosample_comparison','status','source','error','checked_utc'], tsa_rows)
    from collections import Counter
    summary = [('Assembly records', len(genome_rows)), ('Transcript records', len(tsa_rows))]
    summary += [('Assembly ' + k, v) for k, v in sorted(Counter(x['status'] for x in genome_rows).items())]
    summary += [('Transcript ' + k, v) for k, v in sorted(Counter(x['status'] for x in tsa_rows).items())]
    _save_csv(work / 'verification_summary.csv', ['metric','count'], [dict(metric=k,count=v) for k,v in summary])
    (work / 'README.txt').write_text(
        'Verification evidence captured on ' + stamp + ' UTC.\n'
        'VERIFIED_LIVE = assembly accession, reported BioSample and crop-name all agree with live NCBI response.\n'
        'MATCHED_CACHED_METADATA = those fields agree with downloaded NCBI package; not freshly confirmed online.\n'
        'PARTIAL_REVIEW = incomplete field evidence; REVIEW_MISMATCH = at least one field conflicts.\n'
        'ENA TSA XML: a BioSample mention is NOT proof the sample generated the assembly.\n'
        'Manual source review required before marking transcript sources verified.\n'
        'Geographic source attributes and experimental origin are NOT independently verified here.\n'
        'The original master manifest, config CSVs, and sequence FASTAs are left unchanged.\n', encoding='utf-8')
    print('\nSaved Phase 2 reports to:', work)
    for k,v in summary:
        print(f'{k}: {v}')
    return work
