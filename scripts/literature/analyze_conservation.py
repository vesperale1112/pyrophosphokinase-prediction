#!/usr/bin/env python3
"""Reproduce the literature survey's conservation and database summary tables."""

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

import yaml


def read_fasta(path):
    for block in path.read_text().split('>')[1:]:
        header, *lines = block.splitlines()
        yield header, ''.join(lines)


def project_to_reference(reference, target):
    """Semi-global alignment with free target termini; omit target insertions."""
    n, m = len(reference), len(target)
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    moves = [bytearray(m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0] = -3 * i
        moves[i][0] = 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            candidates = (
                scores[i - 1][j - 1] + (3 if reference[i - 1] == target[j - 1] else -1),
                scores[i - 1][j] - 3,
                scores[i][j - 1] - 3,
            )
            move = max(range(3), key=candidates.__getitem__)
            moves[i][j] = move
            scores[i][j] = candidates[move]
    i = n
    j = max(range(m + 1), key=scores[n].__getitem__)
    projected = []
    while i:
        move = moves[i][j] if j else 1
        if move == 0:
            projected.append(target[j - 1])
            i -= 1
            j -= 1
        elif move == 1:
            projected.append('-')
            i -= 1
        else:
            j -= 1
    return ''.join(reversed(projected))


def write_csv(path, fields, rows, encoding='utf-8'):
    with path.open('w', encoding=encoding, newline='') as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def sequence_analysis(reference, source, output, motif, loops):
    records = list(read_fasta(source / 'reviewed_HPPK.fasta'))
    accepted = []
    screen = []
    seen = set()
    for header, seq in records:
        projected = project_to_reference(reference, seq)
        coverage = sum(aa != '-' for aa in projected) / len(reference)
        identity = sum(a == b for a, b in zip(reference, projected)) / len(reference)
        retained = coverage >= 0.8 and identity >= 0.25 and projected not in seen
        screen.append([header.split()[0], len(seq), round(coverage, 4), round(identity, 4), retained])
        if retained:
            accepted.append((header, projected))
            seen.add(projected)
    if not accepted:
        raise ValueError('No homologous sequence passed the documented filters')
    write_csv(output / 'homolog_screen.csv',
              ['accession', 'length', 'reference_coverage', 'identity_over_158', 'retained'], screen)
    # The extra reference row is display-only. The retained reference sequence, if present,
    # is counted once among the accepted input records.
    (output / 'reference_aligned.fasta').write_text(
        '>Ecoli_reference\n' + reference + '\n' + ''.join(f'>{h}\n{a}\n' for h, a in accepted))

    rows = []
    for position, aa in enumerate(reference, 1):
        counts = Counter(a[position - 1] for _, a in accepted if a[position - 1] != '-')
        n = sum(counts.values())
        if not n:
            raise ValueError(f'No covered homologs at residue {position}')
        entropy = -sum(v / n * math.log(v / n, 20) for v in counts.values())
        region = next((f'Loop {i + 1}' for i, loop in enumerate(loops) if position in loop), 'Core')
        rows.append([position, aa, position in motif, region, n, round(100 * n / len(accepted), 2),
                     round(100 * counts[aa] / n, 2), round(1 - entropy, 4),
                     ';'.join(f'{symbol}:{count}' for symbol, count in counts.most_common())])
    write_csv(output / 'conservation_all_positions.csv',
              ['position', 'reference_aa', 'pocket', 'region', 'nongap_n', 'coverage_pct',
               'reference_identity_pct', 'entropy_conservation', 'counts'], rows)

    all_positions = set(range(1, len(reference) + 1))
    groups = {'core': all_positions - set.union(*loops), 'pocket': motif}
    groups.update({f'loop{i + 1}': loop for i, loop in enumerate(loops)})
    groups['all'] = all_positions
    summary = {}
    for name, positions in groups.items():
        selected = [row for row in rows if row[0] in positions]
        summary[name] = {
            'n_positions': len(selected),
            'mean_reference_identity_pct': round(sum(row[6] for row in selected) / len(selected), 2),
            'mean_entropy_conservation': round(sum(row[7] for row in selected) / len(selected), 4),
        }
    return records, accepted, rows, summary


def structure_statistics(source, output):
    snapshot = json.loads((source / 'pdb_entry_snapshot.json').read_text())
    identifiers = (source / 'pdb_ids.txt').read_text().split()
    uniprot = json.loads((source / 'P26281.json').read_text())
    xray = {item['id'] for item in uniprot['uniProtKBCrossReferences']
            if item['database'] == 'PDB' and any(p['key'] == 'Method' and p['value'] == 'X-ray'
                                                for p in item['properties'])}
    if set(identifiers) != xray or set(snapshot) != xray:
        raise ValueError('PDB input snapshot does not cover all frozen X-ray cross-references')
    ignored = {'MG', 'CA', 'NA', 'CL', 'GOL', 'ACT', 'SO4', 'PO4', 'HOH'}
    complex_terms = ('in complex with', 'complexed with', 'ternary complex', 'binary complex', 'inhibitor')
    rows = []
    for identifier in identifiers:
        entry = snapshot[identifier]
        title = entry['struct']['title']
        bound = entry['rcsb_entry_info']['nonpolymer_bound_components']
        if set(bound) - ignored or any(term in title.lower() for term in complex_terms):
            category = 'organic_ligand_complex'
        elif 'apo' in title.lower() or 'unligated' in title.lower() or not bound:
            category = 'apo_or_no_organic_ligand'
        else:
            category = 'metal_only'
        rows.append([identifier, category, ','.join(bound), title,
                     f'https://www.rcsb.org/structure/{identifier}'])
    write_csv(output / 'pdb_classification.csv',
              ['pdb_id', 'class', 'rcsb_bound_components', 'title', 'source'], rows)
    return rows


def foldseek_table(source, output):
    snapshot = json.loads((source / 'foldseek_alignment_snapshot.json').read_text())
    rows = [[x['target'], x['seqId'], x['alnLength'],
             round((x['qEndPos'] - x['qStartPos'] + 1) / x['qLen'] * 100, 2),
             x['eval'], x['score'], x['prob']] for x in snapshot['alignments']]
    write_csv(output / 'foldseek_hits.csv', ['target', 'sequence_identity_pct', 'alignment_length',
              'query_coverage_pct', 'evalue', 'score', 'probability'], rows)
    return len(rows), sum(r[4] <= 1e-5 and r[3] >= 80 for r in rows)


def residue_table(source, output, rows, summary, motif, loops, n_accepted):
    with (source / 'residue_evidence.csv').open(encoding='utf-8') as stream:
        evidence = {row['position']: row for row in csv.DictReader(stream)}
    result = []
    for row in rows:
        position, aa, _, _, n, coverage, identity, entropy, counts = row
        if str(position) not in evidence:
            continue
        e = evidence[str(position)]
        result.append([position, position + 1, aa, '口袋' if position in motif else '补充催化位点',
                       n, coverage, identity, entropy, counts, e['function'], e['mutation_evidence'], e['reference']])
    for index, loop in enumerate(loops, 1):
        start, end = min(loop), max(loop)
        label = f'{start}-{end}'
        e = evidence[label]
        stats = summary[f'loop{index}']
        result.append([label, f'{start + 1}-{end + 1}', f'Loop {index}', '环区', f'{n_accepted}条投影', '',
                       f'{stats["mean_reference_identity_pct"]:.2f}', stats['mean_entropy_conservation'],
                       '位点均值', e['function'], e['mutation_evidence'], e['reference']])
    write_csv(output / 'residue_function_conservation.csv',
              ['项目编号', 'UniProt编号', '参考残基/区段', '分类', '有效序列数', '覆盖率%',
               '参考一致率%', '熵保守性C', '氨基酸计数', '功能角色', '突变证据', '文献DOI或PDB'],
              result, encoding='utf-8-sig')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo-root', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--output-dir', type=Path, help='Optional independent output directory for verification')
    args = parser.parse_args()
    root = args.repo_root.resolve()
    source = root / 'results/literature/source_data'
    output = args.output_dir or source.parent
    output.mkdir(parents=True, exist_ok=True)
    config = yaml.safe_load((root / 'configs/project_config.yaml').read_text())
    reference = next(read_fasta(root / config['paths']['fasta_file']))[1]
    uniprot = json.loads((source / 'P26281.json').read_text())
    if reference != uniprot['sequence']['value'][1:] or len(reference) != config['project']['expected_length']:
        raise ValueError('Repository reference does not match the mature UniProt sequence')
    structure = config['structure_definitions']
    motif = set(structure['pocket_motif_residues'])
    loops = [set(structure[f'loop{k}_residues']) for k in range(1, 4)]
    motif_record = json.loads((root / config['paths']['pocket_motif_json']).read_text())
    if motif != set(motif_record['pocket_motif_residues_5_0A']) or any(
        loop != set(motif_record[f'loop{k}_residues']) for k, loop in enumerate(loops, 1)
    ):
        raise ValueError('Pocket and loop definitions disagree between config and reference JSON')
    records, accepted, rows, summary = sequence_analysis(reference, source, output, motif, loops)
    pdb_rows = structure_statistics(source, output)
    foldseek_total, foldseek_significant = foldseek_table(source, output)
    residue_table(source, output, rows, summary, motif, loops, len(accepted))
    result = {'raw_sequences': len(records), 'accepted_unique_aligned_sequences': len(accepted),
              'region_summary': summary, 'pdb_count': len(pdb_rows),
              'pdb_classes': dict(Counter(row[1] for row in pdb_rows))}
    (output / 'analysis_summary.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2), f'\nFoldseek: {foldseek_significant}/{foldseek_total} filtered/total')


if __name__ == '__main__':
    main()
