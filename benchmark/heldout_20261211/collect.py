"""Collect and freeze the public archive candidate pool before running Scout."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import subprocess
import time
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


PORTAL = 'https://www.ebi.ac.uk/ena/portal/api/search'
SPECIES = (3702, 4530, 4577, 4932, 7227, 6239, 7955, 9606, 10090)
FIELDS = ('experiment_accession', 'study_accession', 'secondary_study_accession',
          'sample_accession', 'experiment_title', 'study_title', 'library_strategy',
          'library_source', 'library_selection', 'library_layout', 'instrument_platform',
          'scientific_name', 'tax_id', 'first_public', 'library_construction_protocol')
ACCESSION = re.compile(rb'\b(?:PRJ(?:NA|EB|DB|CA)|[SED]R[SPRXZ]|SAM(?:N|EA|D)|G(?:SE|SM)|E-MTAB-)\d+\b', re.I)
DATE_WINDOW = 'first_public>=2024-01-01 AND first_public<=2026-12-11'
CELL = re.compile(r'\b(?:single[- _]?cell|scRNA(?:[- ]?seq)?|10x genomics|chromium)\b', re.I)
NUCLEUS = re.compile(r'\b(?:single[- _]?nucle(?:us|i)|snRNA[- ]?seq)\b', re.I)
SMALL = re.compile(r'\b(?:small[- _]?RNA|miRNA|microRNA|piRNA|siRNA)[- _]?(?:seq|profiling|sequencing|library|libraries)\b', re.I)
TARGETED = re.compile(r'\b(?:targeted (?:RNA|transcriptom|gene expression)|RNA amplicon|amplicon RNA|nCounter|AmpliSeq|TempO[- ]?Seq|RASL[- ]?seq|capture panel|Archer FusionPlex)', re.I)
RIBO = re.compile(r'\b(?:ribo[- _]?seq|ribosome profil(?:e|ing)|ribosome footprint(?:s|ing)?)\b', re.I)
IP = re.compile(r'\b(?:[a-z]*CLIP[- _]?seq|[ei]CLIP\b|RIP[- _]?seq|MeRIP[- _]?seq|ChIRP[- _]?seq|RNA immunoprecipitation)\b', re.I)
LONG = re.compile(r'\b(?:iso[- _]?seq|direct RNA (?:seq|sequencing)|long[- _]read (?:transcript|RNA)|full[- _]length transcript)', re.I)
BULK = re.compile(r'\bbulk[- _]?(?:RNA|transcriptom|mRNA)', re.I)
WHOLE = re.compile(r'\b(?:whole[- _]transcriptome|total RNA|poly[- ]?\(?A\)?[- ]?(?:selected|selection|enrich|RNA)|mRNA (?:was |were )?(?:isolated|purified|enriched)|rRNA[- ]?(?:depletion|depleted)|RNA[- _]?seq)', re.I)
SOURCE_EXCLUSION = re.compile(r'\b(?:infect(?:ed|ion|ious|ivity)?|pathogen\w*|virus\w*|viral|virome|virolog\w*|bacteri(?:al|um)|fungal infection|COVID[- ]?19|influenza|SARS[- ]?CoV[- ]?2|HIV|tuberculosis|microbiome|SIV|RSV|vaccin\w*|challenge with)\b', re.I)
PROJECT = re.compile(r'PRJ(?:NA|EB|DB)\d+$')
STUDY = re.compile(r'[SED]RP\d+$')
EXPERIMENT = re.compile(r'[SED]RX\d+$')


def stable(value):
    return hashlib.sha256(f'rnaseq-scout-heldout-20261211-v1|{value}'.encode()).hexdigest()


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(path.suffix + '.part')
    partial.write_bytes(data)
    partial.replace(path)


def jsonfile(path, data):
    atomic(path, (json.dumps(data, indent=2, ensure_ascii=False) + '\n').encode())


def tsv(path, headers, rows):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=headers, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    atomic(path, stream.getvalue().encode())


def download(url, params, timeout=100):
    request = Request(url + '?' + urlencode(params), headers={'User-Agent': 'RNASeqScout-heldout/1.0'})
    for attempt in range(4):
        try:
            with urlopen(request, timeout=timeout) as response:
                return response.read()
        except HTTPError as exc:
            if exc.code not in {408, 429, 500, 502, 503, 504} or attempt == 3:
                raise RuntimeError(f'HTTP {exc.code}: {exc.read()[:250]!r}') from exc
        except (OSError, URLError):
            if attempt == 3:
                raise
        time.sleep(2 ** attempt)


def catalog_ids(roots, output):
    identifiers = set()
    report = []
    allowed = {'.csv', '.tsv', '.json', '.jsonl', '.xml', '.txt', '.md', '.py', '.zip'}
    for root in roots:
        tracked = subprocess.check_output(['git', '-C', str(root), 'ls-files', '-z']).decode().split('\0')
        paths = {root / item for item in tracked if item}
        local_dirs = ['benchmark', 'benchmarks', 'tests/benchmark', 'evaluation', 'case_studies',
                      'batch_heterogeneous_output', 'batch_test_output', 'batch_test_output_v2',
                      'design_inspection_runs', 'manuscript_audit', '.streamlit_batch_output', 'data']
        for name in local_dirs:
            paths.update((root / name).rglob('*'))
        read_count = 0
        for path in sorted(paths):
            if (not path.is_file() or path.suffix.lower() not in allowed or
                    output.resolve() in path.resolve().parents or path.stat().st_size > 120_000_000):
                continue
            identifiers.update(m.group().decode().upper() for m in ACCESSION.finditer(str(path.relative_to(root)).encode()))
            if path.suffix == '.zip':
                try:
                    with zipfile.ZipFile(path) as archive:
                        for member in archive.infolist():
                            if Path(member.filename).suffix in allowed - {'.zip'} and member.file_size <= 75_000_000:
                                data = archive.read(member)
                                identifiers.update(m.group().decode().upper() for m in ACCESSION.finditer(data))
                except zipfile.BadZipFile:
                    continue
            else:
                identifiers.update(m.group().decode().upper() for m in ACCESSION.finditer(path.read_bytes()))
            read_count += 1
        report.append({'checkout': root.name, 'commit': subprocess.check_output(
            ['git', '-C', str(root), 'rev-parse', 'HEAD'], text=True).strip(), 'files_scanned': read_count})
    return identifiers, report


def discovery_queries(expanded=False):
    broad = 'library_strategy="RNA-Seq" AND library_source="TRANSCRIPTOMIC" AND instrument_platform="ILLUMINA"'
    years = ('2024', '2025', '2026') if expanded else ('2025', '2026')
    for species in SPECIES:
        for year in years:
            yield f'bulk_{species}_{year}', (f'{broad} AND tax_eq({species}) AND first_public>={year}-01-01 '
                                            f'AND first_public<={year}-12-31 AND {DATE_WINDOW}'), 10000
    for label, query in {
        'explicit_bulk': f'{broad} AND (experiment_title="*bulk*" OR study_title="*bulk RNA*")',
        'single_cell': 'library_strategy="RNA-Seq" AND (experiment_title="*scRNA*" OR experiment_title="*single cell*" OR study_title="*single-cell*")',
        'single_nucleus': 'library_strategy="RNA-Seq" AND (experiment_title="*snRNA*" OR study_title="*single-nucleus*")',
        'small_rna': '(library_strategy="miRNA-Seq" OR library_strategy="ncRNA-Seq" OR library_strategy="small RNA-Seq")',
        'targeted': '(experiment_title="*targeted RNA*" OR experiment_title="*AmpliSeq*" OR study_title="*targeted RNA*" OR study_title="*TempO-Seq*")',
        'ribosome': '(experiment_title="*Ribo-seq*" OR study_title="*ribosome profiling*" OR study_title="*ribosome footprint*")',
        'rna_ip': '(experiment_title="*CLIP-seq*" OR experiment_title="*RIP-seq*" OR study_title="*CLIP-seq*" OR study_title="*MeRIP*")',
        'long_read': '(experiment_title="*Iso-Seq*" OR study_title="*direct RNA sequencing*" OR study_title="*long-read RNA*")',
    }.items():
        taxa = ' OR '.join(f'tax_eq({species})' for species in SPECIES)
        yield label, f'({taxa}) AND {DATE_WINDOW} AND ({query})', 12000


def get_search(cache, job):
    name, query, limit = job
    path = cache / f'{name}.tsv.gz'
    if not path.exists():
        parameters = dict(result='read_experiment', format='tsv', fields=','.join(FIELDS), query=query, limit=limit)
        data = download(PORTAL, parameters)
        header = data.split(b'\n', 1)[0].decode().split('\t')
        if set(FIELDS) - set(header):
            raise ValueError(f'{name}: unexpected ENA header {header}')
        atomic(path, gzip.compress(data, mtime=0))
    data = gzip.decompress(path.read_bytes())
    row_count = sum(1 for _ in csv.DictReader(io.StringIO(data.decode()), delimiter='\t'))
    return name, {'query': query, 'limit': limit, 'returned_rows': row_count,
                  'compressed_sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


def candidate_class(row):
    local = ' '.join(row.get(key, '') for key in ['experiment_title', 'library_construction_protocol'])
    study = row['study_title']
    strategy, source, selection = (row[key].lower() for key in ('library_strategy', 'library_source', 'library_selection'))
    if SOURCE_EXCLUSION.search(f'{study} {local}'):
        return None
    if 'rna' in strategy and ('mirna' in strategy or 'small' in strategy or SMALL.search(local)):
        return ('small_rna', 0) if 'mirna' in strategy or SMALL.search(local) else None
    if RIBO.search(local):
        return 'ribosome', 0 if strategy == 'rna-seq' else 1
    if IP.search(local):
        return 'rna_ip', 0 if strategy == 'rna-seq' else 1
    if TARGETED.search(local):
        return 'targeted', 0 if strategy == 'rna-seq' else 1
    if LONG.search(local) and row['instrument_platform'] != 'ILLUMINA':
        return 'long_read', 0 if strategy == 'rna-seq' else 1
    if strategy != 'rna-seq':
        return None
    if NUCLEUS.search(local):
        return 'single_nucleus', 0 if source == 'transcriptomic' else 1
    if CELL.search(local) and (not re.search(r'\bsingle[- ]cell suspension\b', local, re.I) or
                               re.search(r'\b(?:scRNA[- ]?seq|single[- ]cell (?:RNA|transcriptom)|Chromium|10x genomics)\b', local, re.I)):
        return 'single_cell', 0 if source == 'transcriptomic' else 1
    if (source != 'transcriptomic' or row['instrument_platform'] != 'ILLUMINA' or
            any(pattern.search(f'{study} {local}') for pattern in (CELL, NUCLEUS, SMALL, TARGETED, RIBO, IP, LONG))):
        return None
    if BULK.search(local):
        return 'bulk', 0
    if BULK.search(study) and WHOLE.search(local):
        return 'bulk', 1
    if (selection in {'polya', 'oligo-dt', 'random', 'cdna', 'inverse rrna selection', 'rrna depletion'} and
            WHOLE.search(row['library_construction_protocol']) and
            re.search(r'\b(?:poly[- ]?\(?a\)?|oligo[- ]?d\(?t|mrna|rRNA|ribosomal RNA|total RNA|whole[- ]transcriptome)\b',
                      row['library_construction_protocol'], re.I)):
        return 'bulk', 2
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--prior', type=Path, action='append', default=[])
    parser.add_argument('--expanded', action='store_true')
    parser.add_argument('--cache-only', action='store_true')
    args = parser.parse_args()
    data_dir = args.output / 'audit'
    cache = data_dir / 'ena_queries'
    query_reports = {}
    if args.cache_only:
        prior = set((data_dir / 'prior_accessions.txt').read_text().splitlines())
        scanned = []
    else:
        prior, scanned = catalog_ids(args.prior, args.output)
        atomic(data_dir / 'prior_accessions.txt', ('\n'.join(sorted(prior)) + '\n').encode())
        jsonfile(data_dir / 'prior_inventory.json', {'sources': scanned, 'identifiers': len(prior)})
        print(f'Prior inventory: {len(prior)} identifiers from {sum(r["files_scanned"] for r in scanned)} files', flush=True)
    queries = list(discovery_queries(args.expanded))
    if args.cache_only:
        extra = data_dir / 'supplemental_queries.json'
        if extra.exists():
            queries.extend((name, report['query'], report['limit']) for name, report in json.loads(extra.read_text()).items())
        queries = [work for work in queries if (cache / f'{work[0]}.tsv.gz').exists()]
    with ThreadPoolExecutor(max_workers=7) as pool:
        futures = {pool.submit(get_search, cache, work): work for work in queries}
        for future in as_completed(futures):
            job_name, query, limit = futures[future]
            try:
                _, query_reports[job_name] = future.result()
                print(f'ENA {job_name}: {query_reports[job_name]["returned_rows"]} rows', flush=True)
            except (RuntimeError, OSError, ValueError) as exc:
                query_reports[job_name] = {'query': query, 'limit': limit, 'error': str(exc)}
                print(f'ENA {job_name}: {exc}', flush=True)

    by_experiment = {}
    rejected = Counter()
    for name, info in sorted(query_reports.items()):
        if 'error' in info:
            continue
        with gzip.open(cache / f'{name}.tsv.gz', 'rt', encoding='utf-8', newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                if None in row or any(row[field] is None for field in FIELDS):
                    rejected['incomplete_tsv'] += 1
                    continue
                project, study, accession = (row[field] for field in ('study_accession', 'secondary_study_accession', 'experiment_accession'))
                if accession in by_experiment:
                    continue
                identifiers = {project, study, accession, row['sample_accession'], row['run_accession']}
                identifiers.update(m.group().decode().upper() for m in ACCESSION.finditer(row['experiment_title'].encode()))
                if prior.intersection(identifiers):
                    rejected['archived_accession_overlap'] += 1
                    continue
                if not (PROJECT.fullmatch(project) and STUDY.fullmatch(study) and EXPERIMENT.fullmatch(accession)):
                    rejected['incomplete_identifiers'] += 1
                    continue
                result = candidate_class(row)
                if result is None:
                    rejected['insufficient_or_excluded_screening_evidence'] += 1
                    continue
                stratum, rank = result
                by_experiment[accession] = dict(row, stratum=stratum, priority=rank, discovery_query=name)
    groups = Counter((r['stratum'], r['study_accession']) for r in by_experiment.values())
    candidates = sorted(by_experiment.values(), key=lambda r: (r['stratum'], r['priority'], stable(r['experiment_accession'])))
    # Retain two independently ordered candidates per project and stratum for source validation.
    cap = Counter()
    retained = []
    for row in candidates:
        key = row['stratum'], row['study_accession']
        if cap[key] < 2:
            cap[key] += 1
            retained.append(row)
    prefix = 'cache_' if args.cache_only else ''
    atomic(data_dir / (prefix + 'candidates.jsonl.gz'), gzip.compress(b''.join(
        (json.dumps(row, ensure_ascii=False) + '\n').encode() for row in retained), mtime=0))
    project_counts = dict(sorted(Counter(stratum for stratum, project in groups).items()))
    jsonfile(data_dir / (prefix + 'discovery.json'), {'source': PORTAL, 'prior_sources': scanned,
        'prior_count': len(prior), 'queries': query_reports, 'filtered_rows': dict(rejected),
        'candidate_projects_by_stratum': project_counts, 'retained_candidates': len(retained)})
    print('Candidate projects:', project_counts, flush=True)


if __name__ == '__main__':
    main()
