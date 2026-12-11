#!/usr/bin/env python3
"""
Builds a contig-level GFA graph from a Flye assembly.

Usage: flye_contig_graph.py assembly.fasta assembly_info.txt 1> assembly.gfa 2> assembly.tsv

Steps:
  1. Autocycler compress and cluster on the whole assembly (cluster with --no_refine, so
     near-identical contigs share a cluster).
  2. Discard qc_fail clusters (contigs contained in other contigs).
  3. Autocycler trim on each qc_pass cluster.
  4. From each cluster, keep the deepest contig (Flye's cov. column).
  5. Add links: from the trimmed graph if the contig was trimmed, otherwise a circularising link
     if Flye called the contig circular.

The GFA goes to stdout, and a table with one row per input contig goes to stderr.

Requires autocycler in PATH.
"""

import csv
import pathlib
import shutil
import subprocess
import sys
import tempfile


FLIP = {'+': '-', '-': '+'}
COMPLEMENT = str.maketrans('ACGTacgt', 'TGCAtgca')
LINK_STRANDS = {'circular': ('+', '+'), 'hairpin_start': ('-', '+'), 'hairpin_end': ('+', '-')}


def main():
    if len(sys.argv) != 3:
        sys.exit('Usage: flye_contig_graph.py assembly.fasta assembly_info.txt')
    fasta_filename, info_filename = sys.argv[1:]
    lengths = load_fasta_lengths(fasta_filename)
    info = load_info(info_filename)
    with tempfile.TemporaryDirectory() as temp_dir:
        clusters, kept = build_contigs(pathlib.Path(temp_dir), fasta_filename, lengths, info)
    print_gfa(kept)
    print_table(lengths, info, clusters, kept)


def build_contigs(temp_dir, fasta_filename, lengths, info):
    """
    Returns {name: (cluster, passed_qc)} for clustered contigs and {name: (sequence, links)} for
    kept contigs.
    """
    assemblies_dir, autocycler_dir = temp_dir / 'assemblies', temp_dir / 'autocycler'
    assemblies_dir.mkdir()
    shutil.copy(fasta_filename, assemblies_dir / 'flye.fasta')
    run(['autocycler', 'compress', '-i', assemblies_dir, '-a', autocycler_dir,
         '--max_contigs', '1000000'])
    run(['autocycler', 'cluster', '-a', autocycler_dir, '--no_refine', '--cutoff', '0.1',
         '--max_contigs', '1000000'])
    clusters = load_clusters(autocycler_dir / 'clustering' / 'clustering.tsv')
    kept = {}
    for cluster_dir in sorted((autocycler_dir / 'clustering' / 'qc_pass').glob('cluster_*')):
        run(['autocycler', 'trim', '-c', cluster_dir, '--mad', '0'])
        segments, graph_links, paths = load_gfa(cluster_dir / '2_trimmed.gfa')
        name, path = max(paths.items(), key=lambda p: info[p[0]][0])
        seq = ''.join(segments[u] if s == '+' else reverse_complement(segments[u])
                      for u, s in path)
        trimmed = len(seq) < lengths[name]
        kept[name] = seq, get_links(path, graph_links, trimmed, info[name][1] == 'Y')
    return clusters, kept


def get_links(path, graph_links, trimmed, flye_circular):
    if not trimmed:
        return ['circular'] if flye_circular else []
    first, last = path[0], path[-1]
    if (*last, *first) in graph_links:
        return ['circular']
    hairpins = {'hairpin_start': (first[0], FLIP[first[1]], *first),
                'hairpin_end': (*last, last[0], FLIP[last[1]])}
    return [link for link, graph_link in hairpins.items() if graph_link in graph_links]


def print_gfa(kept):
    print('H\tVN:Z:1.0')
    contigs = sorted(kept.items(), key=lambda c: len(c[1][0]), reverse=True)
    for name, (seq, _) in contigs:
        print(f'S\t{name}\t{seq}')
    for name, (_, links) in contigs:
        for link in links:
            print(f'L\t{name}\t{LINK_STRANDS[link][0]}\t{name}\t{LINK_STRANDS[link][1]}\t0M')


def print_table(lengths, info, clusters, kept):
    print('contig\tlength\tdepth\tcirc\tcluster\tstatus\tout_length\ttrimmed\tlinks',
          file=sys.stderr)
    for name, length in lengths.items():
        cluster, passed_qc = clusters.get(name, ('-', False))
        if name in kept:
            seq, links = kept[name]
            output = ['kept', len(seq), length - len(seq), ','.join(links) or 'none']
        else:
            output = [('too_short' if name not in clusters else
                       'lower_depth' if passed_qc else 'contained'), '-', '-', '-']
        row = [name, length, *info[name], cluster, *output]
        print('\t'.join(str(x) for x in row), file=sys.stderr)


def load_gfa(filename):
    """
    Returns segment sequences, the set of links (in both orientations) and {contig name: path},
    where each path is a list of (unitig, strand) tuples.
    """
    segments, links, paths = {}, set(), {}
    with open(filename) as f:
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if parts[0] == 'S':
                segments[parts[1]] = parts[2]
            elif parts[0] == 'L':
                a, a_strand, b, b_strand = parts[1:5]
                links.add((a, a_strand, b, b_strand))
                links.add((b, FLIP[b_strand], a, FLIP[a_strand]))
            elif parts[0] == 'P':
                header = next(t[5:] for t in parts[4:] if t.startswith('HD:Z:'))
                paths[header.split()[0]] = [(p[:-1], p[-1]) for p in parts[2].split(',')]
    return segments, links, paths


def load_clusters(filename):
    """
    Returns {contig name: (cluster, passed_qc)} from Autocycler's clustering.tsv.
    """
    with open(filename) as f:
        return {r['contig_name']: (int(r['all_clusters']), r['passing_clusters'] != 'none')
                for r in csv.DictReader(f, delimiter='\t')}


def load_fasta_lengths(filename):
    """
    Returns {contig name: sequence length}, in file order.
    """
    with open(filename) as f:
        records = (r.partition('\n') for r in f.read().split('>')[1:])
        return {header.split()[0]: len(''.join(seq.split())) for header, _, seq in records}


def load_info(filename):
    """
    Returns {contig name: (depth, circ)} from Flye's assembly_info.txt.
    """
    with open(filename) as f:
        return {parts[0]: (int(parts[2]), parts[3])
                for parts in (line.split('\t') for line in f if not line.startswith('#'))}


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def run(command):
    command = [str(c) for c in command]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f'Error: command failed: {" ".join(command)}\n{result.stderr}')


if __name__ == '__main__':
    main()
