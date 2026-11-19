#!/usr/bin/env python3
"""Recover converged energies from failed RKS outputs for provisional barriers.

Uses results/job_status.csv as the classification snapshot. Completed energies
are preserved from that snapshot. Only failed jobs are considered for recovery;
pending jobs and unconverged SCF iteration energies are excluded. Recovery does
not imply normal termination or a stable wavefunction. Existing workflow result
files are never changed; only the separate recovery reports are replaced.
"""

import argparse
import math
from pathlib import Path
import re

from workflow import FLOAT, HARTREE_TO_KCAL, aggregate_barriers, read_csv, write_csv


ROOT = Path(__file__).resolve().parent


def category_distribution(statuses, mapping, recovered):
    """Count existing reaction-direction labels, without reclassifying jobs.

    A shared structure may belong to multiple categories. Job rows count unique
    jobs within each category, but percentages describe category memberships
    (not a disjoint partition of jobs). Reaction rows are disjoint per direction.
    Pending jobs are counted separately and are not treated as failed.
    """
    status = {r['structure_id']: r['status'] for r in statuses}
    rows = []
    for direction, key in [('forward', 'cat_f'), ('backward', 'cat_b')]:
        for unit in ('unique_job_category_membership', 'reaction'):
            groups = {category: {} for category in ('easy', 'intermediate', 'difficult')}
            for r in mapping:
                identity = r['structure_id'] if unit == 'unique_job_category_membership' else r['reaction']
                groups[r[key]].setdefault(identity, set()).add(r['structure_id'])
            failed_counts = {
                category: sum(any(status.get(sid) == 'failed' for sid in sids) for sids in group.values())
                for category, group in groups.items()
            }
            denominator = sum(failed_counts.values())
            for category, group in groups.items():
                n = len(group)
                failed = failed_counts[category]
                rows.append(dict(
                    direction=direction, counting_unit=unit, category=category,
                    n_total=n, n_failed=failed,
                    n_pending=sum(any(status.get(sid) == 'pending' for sid in sids) for sids in group.values()),
                    n_failed_with_recovered_energy=sum(
                        any(status.get(sid) == 'failed' and sid in recovered for sid in sids)
                        for sids in group.values()),
                    failure_rate_percent=100*failed/n if n else '',
                    share_of_failed_category_memberships_percent=100*failed/denominator if denominator else '',
                    shared_jobs_can_overlap_categories=(unit == 'unique_job_category_membership')))
    return rows


def recover_energy(text):
    """Extract the final reported total following the last SCF convergence."""
    convergence = list(re.finditer(r'SCF\s+CONVERGED\s+AFTER', text))
    stability = re.findall(r'wavefunction is\s+(stable|unstable)', text, re.I)
    result = dict(energy_hartree='', energy_source='', stability=stability[-1].lower() if stability else 'unknown',
                  recovery_reason='no_scf_convergence')
    if not convergence:
        return result
    tail = text[convergence[-1].end():]
    patterns = [
        ('final_single_point', r'^\s*FINAL SINGLE POINT ENERGY\s+(' + FLOAT + ')'),
        ('total_scf_energy', r'TOTAL SCF ENERGY\s*\n\s*-+\s*\n\s*Total Energy\s*:\s*(' + FLOAT + r')\s+Eh'),
        ('final_integration_energy', r'^\s*Total energy after final integration\s*:\s*(' + FLOAT + r')\s+Eh'),
    ]
    for source, pattern in patterns:
        matches = list(re.finditer(pattern, tail, re.M))
        if matches:
            energy = float(matches[-1].group(1).replace('D', 'E').replace('d', 'e'))
            if math.isfinite(energy):
                result.update(energy_hartree=energy, energy_source=source, recovery_reason='recovered_converged_energy')
                return result
    result['recovery_reason'] = 'no_post_convergence_total_energy'
    return result


def analyze(root, output_dir):
    statuses = [r for r in read_csv(root/'results/job_status.csv') if r['batch'] == 'rks']
    energies, recovered, audit = {}, set(), []
    for row in statuses:
        sid = row['structure_id']
        if row['status'] == 'complete':
            energy = float(row['energy_hartree'])
            if math.isfinite(energy):
                energies[sid] = energy
        elif row['status'] == 'failed':
            path = root/'outputs/rks'/(row['job_id'] + '.out')
            record = recover_energy(path.read_text(errors='replace')) if path.exists() else dict(
                energy_hartree='', energy_source='', stability='unknown', recovery_reason='missing_output')
            audit.append(dict(job_id=row['job_id'], structure_id=sid, original_reason=row['reason'],
                              output=str(path.relative_to(root)), **record))
            if record['energy_hartree'] != '':
                energies[sid] = record['energy_hartree']
                recovered.add(sid)
    mapping = read_csv(root/'manifests/structure_map.csv')
    references = {r['rxn']: r for r in read_csv(root/'manifests/test_reactions.csv')}
    by_reaction = {}
    for row in mapping:
        by_reaction.setdefault(row['reaction'], set()).add(row['structure_id'])
    barriers = aggregate_barriers(mapping, energies)
    for row in barriers:
        used = sorted(by_reaction[row['reaction']] & recovered)
        ref = references[row['reaction']]
        row.update(cat_f=ref['cat_f'], cat_b=ref['cat_b'], ref_forward_kcal_mol=ref['ref_f'],
                   ref_backward_kcal_mol=ref['ref_b'], forward_error_kcal_mol='', backward_error_kcal_mol='',
                   uses_recovered_energy=bool(used), recovered_structures=';'.join(used))
        if row['status'] == 'complete':
            row['forward_error_kcal_mol'] = row['forward_kcal_mol'] - float(ref['ref_f'])
            row['backward_error_kcal_mol'] = row['backward_kcal_mol'] - float(ref['ref_b'])
            if used:
                row['status'] = 'complete_with_recovered_energy'
    stats = []
    for subset in ('validated_only', 'with_recovered_energy'):
        selected = [r for r in barriers if r['status'] != 'incomplete' and (
            r['uses_recovered_energy'] == (subset == 'with_recovered_energy'))]
        for direction in ('forward', 'backward'):
            errors = [r[direction+'_error_kcal_mol'] for r in selected]
            n = len(errors)
            stats.append(dict(subset=subset, direction=direction, n_reactions=n,
                              mean_error_kcal_mol=sum(errors)/n if n else '',
                              mae_kcal_mol=sum(abs(e) for e in errors)/n if n else '',
                              rmse_kcal_mol=math.sqrt(sum(e*e for e in errors)/n) if n else ''))
    write_csv(output_dir/'rks_barriers_failed.csv', barriers)
    write_csv(output_dir/'rks_failed_energy_audit.csv', audit, fields=[
        'job_id', 'structure_id', 'original_reason', 'output', 'energy_hartree', 'energy_source', 'stability', 'recovery_reason'])
    write_csv(output_dir/'rks_statistics_failed.csv', stats)
    write_csv(output_dir/'rks_failed_category_distribution.csv', category_distribution(statuses, mapping, recovered))
    print(f'Failed RKS jobs: {len(audit)}; recovered energies: {len(recovered)}')
    print(f'Available reactions: {sum(r["status"] != "incomplete" for r in barriers)}; '
          f'complete reactions using recovered energies: {sum(r["status"] == "complete_with_recovered_energy" for r in barriers)}')
    print(f'Reports: {output_dir}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT/'results')
    args = parser.parse_args()
    analyze(ROOT, args.output_dir.resolve())


if __name__ == '__main__':
    main()
