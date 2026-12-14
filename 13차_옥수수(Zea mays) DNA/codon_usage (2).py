import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from itertools import product

# Standard genetic code: codons ordered by T, C, A, G at each position.
GENETIC_CODE = dict(zip(map(''.join, product('TCAG', repeat=3)),
                        'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
STOP = {c for c, aa in GENETIC_CODE.items() if aa == '*'}


def read_fasta(path):
    record_id, parts = None, []
    with path.open(encoding='utf-8-sig') as file:
        for raw in file:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if record_id is not None:
                    yield record_id, ''.join(parts).upper()
                header = line[1:].split()
                if not header:
                    raise ValueError('FASTA header has no record ID')
                record_id, parts = header[0], []
            elif record_id is None:
                raise ValueError('Expected a FASTA header before sequence data')
            else:
                parts.append(line)
    if record_id is not None:
        yield record_id, ''.join(parts).upper()


def count_codons(path):
    # counts[아미노산][코돈] = 관찰 횟수
    counts = defaultdict(Counter)
    accepted, rejected = 0, []
    for record_id, seq in read_fasta(path):
        codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
        if not seq:
            reason = 'empty sequence'
        elif set(seq) - set('ACGT'):
            reason = 'non-ACGT character'
        elif len(seq) % 3:
            reason = 'length is not a multiple of 3'
        elif any(c in STOP for c in codons[:-1]):
            reason = 'internal stop codon'
        else:
            if codons[-1] in STOP:
                codons.pop()
            for codon in codons:
                counts[GENETIC_CODE[codon]][codon] += 1
            accepted += 1
            continue
        rejected.append((record_id, reason))
    return counts, accepted, rejected


def summarize(counts):
    groups = defaultdict(list)
    for codon, aa in sorted(GENETIC_CODE.items()):
        if aa != '*':
            groups[aa].append(codon)
    rows = []
    for aa, codons in sorted(groups.items()):
        total = sum(counts[aa].values())
        for codon in codons:
            count = counts[aa][codon]
            pct = 100 * count / total if total else None
            rows.append((aa, codon, count, total, pct))
    return rows


def plot(rows, path):
    groups = defaultdict(list)
    for row in rows:
        groups[row[0]].append(row)
    fig, axes = plt.subplots(5, 4, figsize=(13, 11), sharey=True,
                             layout='constrained', facecolor='#FDFDFF')
    for ax, (aa, group) in zip(axes.flat, groups.items()):
        ax.set_facecolor('#FDFDFF')
        ax.set_title(f'{aa}  (n={group[0][3]})')
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 50, 100])
        ax.grid(axis='y', color='#E2E6F0')
        ax.set_axisbelow(True)
        if group[0][3]:
            ax.bar([r[1] for r in group], [r[4] for r in group], color='#1751D0')
            if len(group) > 1:
                ax.axhline(100 / len(group), color='#505A74', linestyle='--', lw=1)
        else:
            ax.set_xticks(range(len(group)), [r[1] for r in group])
            ax.text(.5, .5, 'No observations', ha='center', transform=ax.transAxes)
        ax.tick_params(axis='x', labelsize=8)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Codon usage by amino acid | dashed line: equal usage')
    fig.supylabel('Within-amino-acid usage (%)')
    fig.savefig(path, dpi=160)
    plt.close(fig)


def write_csv(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description='Count synonymous codon usage in CDS FASTA records.')
    parser.add_argument('fasta', type=Path)
    parser.add_argument('--out', type=Path, default=Path('codon_results'))
    args = parser.parse_args()
    counts, accepted, rejected = count_codons(args.fasta)
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / 'rejected_cds.csv', ['id', 'reason'], rejected)
    if not sum(c.total() for c in counts.values()):
        parser.error(f'No sense codons counted; check {args.out / "rejected_cds.csv"}')
    rows = summarize(counts)
    write_csv(args.out / 'codon_usage.csv',
              ['amino_acid', 'codon', 'count', 'amino_acid_total', 'usage_pct'], rows)
    plot(rows, args.out / 'codon_usage.png')
    print(f'Accepted CDS: {accepted}; excluded CDS: {len(rejected)}; output: {args.out}')


if __name__ == '__main__':
    main()
