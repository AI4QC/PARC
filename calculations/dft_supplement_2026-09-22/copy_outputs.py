#!/usr/bin/env python3
"""Copy native outputs from every job state without changing calculation files.

By default the newest timestamped attempt containing job.out is copied to
outputs/<batch>/<job_id>.out. This is not necessarily a successful attempt.
With --all-attempts, inspect all attempts and copy only the newest successful
attempt's output, or the first available output if none succeeded. Success is
determined from the workflow's per-attempt result.json (success: true).
Pending jobs without output files cannot be copied. Running outputs are copied
as they currently exist; run again after workers finish for complete files.
"""

import argparse
import csv
import json
from pathlib import Path
import shutil


ROOT = Path(__file__).resolve().parent


def successful_attempt(output):
    """Use recorded workflow validation, not merely an energy in the output."""
    try:
        result = json.loads((output.parent / 'result.json').read_text())
    except (OSError, ValueError):
        return False
    return isinstance(result, dict) and result.get('success') is True


def copy_outputs(root, destination, batches=None, all_attempts=False, dry_run=False):
    with (root / 'manifests' / 'jobs.csv').open(newline='') as stream:
        jobs = list(csv.DictReader(stream))
    known = {job['batch'] for job in jobs}
    if batches and not batches <= known:
        raise ValueError('Unknown batches: ' + ', '.join(sorted(batches - known)))
    counts = dict(jobs=0, copied=0, missing=0, files=0)
    for job in jobs:
        batch, job_id = job['batch'], job['job_id']
        if batches and batch not in batches:
            continue
        # Manifest identifiers must remain single path components.
        for value in (batch, job_id):
            if not value or value in ('.', '..') or Path(value).name != value:
                raise ValueError('Unsafe manifest identifier: ' + value)
        counts['jobs'] += 1
        runroot = root / 'runs' / job_id
        outputs = sorted(runroot.glob('*/*.out'), key=lambda p: (p.parent.name, p.name))
        native = [p for p in outputs if p.name == 'job.out']
        if not outputs:
            counts['missing'] += 1
            continue
        candidates = native or outputs
        chosen = candidates[-1]
        if all_attempts:
            successful = [source for source in candidates if successful_attempt(source)]
            chosen = successful[-1] if successful else candidates[0]
        targets = [(chosen, destination / batch / (job_id + '.out'))]
        for source, target in targets:
            if source.resolve() == target.resolve():
                raise ValueError('Destination would overwrite source: ' + str(source))
            if not dry_run:
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
            counts['files'] += 1
        counts['copied'] += 1
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs',
                        help='Destination (default: outputs beside this script); existing copies are replaced')
    parser.add_argument('--batch', help='Comma-separated batch names (default: all batches)')
    parser.add_argument('--all-attempts', action='store_true',
                        help='Search all attempts; copy newest success, or first output if none succeeded')
    parser.add_argument('--dry-run', action='store_true', help='Count files without creating or changing anything')
    args = parser.parse_args()
    batches = set(args.batch.split(',')) if args.batch else None
    try:
        counts = copy_outputs(ROOT, args.output_dir.resolve(), batches, args.all_attempts, args.dry_run)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'ERROR: {exc}\n')
    action = 'Would copy' if args.dry_run else 'Copied'
    print(f"{action} {counts['files']} output files from {counts['copied']} of {counts['jobs']} jobs.")
    print(f"Jobs without an output: {counts['missing']}")
    print(f'Destination: {args.output_dir.resolve()}')


if __name__ == '__main__':
    main()
