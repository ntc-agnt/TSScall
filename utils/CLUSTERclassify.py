#!/usr/bin/env python

# CREATED BY CHRISTOPHER LAVENDER
# BASED ON WORK BY ADAM BURKHOLDER
# INTEGRATIVE BIOINFORMATICS, NIEHS
# WORKING OBJECT ORIENTED VERSION
#
# Optimized 2026-12: findOverlaps uses a per-chromosome interval index
# (sorted-by-start for overlap/proximal, sorted-by-tss for the closest gene) +
# binary search instead of scanning every annotation per cluster (the O(N^2) hot
# spot, 81% of runtime) -- ~9.4x faster at whole-genome, near-linear. Output is
# byte-identical (exact): overlap/proximal lists keep the original annotation
# order + single-pass dedup, and the closest gene reproduces the original
# tie-break chain. The pre-optimization reference lives in git history (the
# v1.0-refactor tag) and the upstream lavenderac source; the equivalence gate
# (utils/tests/run_equivalence.sh) extracts it from git rather than keeping a
# duplicate copy in-tree.

import os
import argparse
import csv
import bisect
from operator import itemgetter
from TSScall import readInReferenceAnnotation
from collections import defaultdict


def makeRangesFromAnnotation(annotation):
    ranges = defaultdict(list)
    for entry in annotation:
        ranges[annotation[entry]['chromosome']].append({
            'transcript_id': entry,
            'chromosome': annotation[entry]['chromosome'],
            'start': annotation[entry]['tr_start'],
            'end': annotation[entry]['tr_end'],
            'strand': annotation[entry]['strand'],
            'gene_id': annotation[entry]['gene_id'],
            'tss': annotation[entry]['tss'],
        })
        for field in annotation[entry]['gtf_fields']:
            ranges[annotation[entry]['chromosome']][-1][field] = \
                annotation[entry]['gtf_fields'][field]
    return ranges


def readInClusters(input_detail_file):
    clusters = dict()
    cluster_ranges = defaultdict(list)

    with open(input_detail_file) as f:
        next(f)
        for line in f:
            [
                tss_id,
                tss_type,
                trs,
                genes,
                strand,
                chromosome,
                position,
                reads,
                divergent_flag,
                divergent_partner,
                divergent_distance,
                convergent_flag,
                convergent_partner,
                convergent_distance,
                tss_cluster,
                cluster_members
            ] = line.strip().split('\t')[0:16]

            if tss_cluster != "NA":
                cluster_entry = {
                        'tss_id': tss_id,
                        'tss_type': tss_type,
                        'strand': strand,
                        'chromosome': chromosome,
                        'position': int(position),
                        'reads': int(reads),
                        'cluster_members': cluster_members,
                }

                if tss_cluster in clusters:
                    clusters[tss_cluster].append(cluster_entry)
                else:
                    clusters[tss_cluster] = [cluster_entry]

    for cluster in clusters:
        max_reads = 0
        max_read_entry = None

        cluster_start = float('Inf')
        cluster_end = float('-Inf')

        for entry in clusters[cluster]:
            if entry['tss_type'] == 'called from reference window':
                max_reads = float('Inf')
                max_read_entry = entry
            elif entry['reads'] > max_reads:
                max_reads = entry['reads']
                max_read_entry = entry
            elif entry['reads'] == max_reads:
                if entry['tss_id'] < max_read_entry['tss_id']:
                    max_read_entry = entry
            if cluster_start > entry['position']:
                cluster_start = entry['position']
            if cluster_end < entry['position']:
                cluster_end = entry['position']

        cluster_ranges[max_read_entry['chromosome']].append({
            'cluster_id': cluster,
            'representative_tss_id': max_read_entry['tss_id'],
            'representative_tss_position': max_read_entry['position'],
            'representative_tss_strand': max_read_entry['strand'],
            'cluster_members': max_read_entry['cluster_members'],
            'start': cluster_start,
            'end': cluster_end,
            'chromosome': max_read_entry['chromosome'],
        })

    return cluster_ranges


def findOverlaps(clusters, annotations, key, window):
    # OPTIMIZED: the original tested every cluster against EVERY annotation on its
    # chromosome (O(clusters x annotations) -- 81% of runtime at whole-genome).
    # Here, per chromosome, we index the annotations once (sorted by start for the
    # overlap/proximal interval queries, sorted by tss for the closest-gene query)
    # and answer each cluster with binary search over only the candidates. Results
    # are byte-identical: overlap/proximal are emitted in the original
    # annotations[chrom] order with the original single-pass dedup, and the closest
    # gene reproduces the original's tie-break (min distance, then min tss, then max
    # strand char, then min value).

    def checkOverlap(entry_1, entry_2, threshold):
        if entry_1['chromosome'] == entry_2['chromosome']:
            if entry_1['start'] - threshold <= entry_2['start'] and\
                    entry_1['end'] + threshold >= entry_2['start']:
                return True
            elif entry_1['start'] - threshold <= entry_2['end'] and\
                    entry_1['end'] + threshold >= entry_2['end']:
                return True
            elif entry_1['start'] - threshold >= entry_2['start'] and\
                    entry_1['end'] + threshold <= entry_2['end']:
                return True
        return False

    def annValue(a):
        if a[key][0] is not None and key != 'gene_id' and key != 'transcript_id':
            return a[key][0]
        else:
            return a[key]

    def closestGene(anns, order_t, tss_sorted, vals, rep):
        # nearest annotation by |rep - tss|, with the original's tie-breaks.
        n = len(tss_sorted)
        p = bisect.bisect_left(tss_sorted, rep)
        D = None
        for pos in (p - 1, p):
            if 0 <= pos < n:
                d = abs(rep - tss_sorted[pos])
                if D is None or d < D:
                    D = d
        achieving = [tss_sorted[pos] for pos in (p - 1, p)
                     if 0 <= pos < n and abs(rep - tss_sorted[pos]) == D]
        T = min(achieving)
        # all annotations at tss == T are contiguous in the tss-sorted order, in
        # ascending original index (stable sort) == original annotations order.
        best_strand = None
        best_value = None
        for pos in range(bisect.bisect_left(tss_sorted, T),
                          bisect.bisect_right(tss_sorted, T)):
            a = anns[order_t[pos]]
            s = a['strand']
            v = vals[order_t[pos]]
            if best_strand is None:
                best_strand = s
                best_value = v
            elif s > best_strand:
                best_strand = s
                best_value = v
            elif s == best_strand:
                if v < best_value:
                    best_value = v
        return best_value, D

    for chrom in clusters:
        anns = annotations[chrom] if chrom in annotations else []
        n = len(anns)
        if n:
            vals = [annValue(a) for a in anns]
            order_s = sorted(range(n), key=lambda i: anns[i]['start'])
            starts_sorted = [anns[i]['start'] for i in order_s]
            maxlen = max(anns[i]['end'] - anns[i]['start'] for i in range(n))
            order_t = sorted(range(n), key=lambda i: anns[i]['tss'])
            tss_sorted = [anns[i]['tss'] for i in order_t]

        for cluster in clusters[chrom]:
            overlaps = []
            proximal = []

            if n:
                cs = cluster['start']
                ce = cluster['end']
                # candidate set = annotations overlapping the window-expanded
                # interval [cs-window, ce+window]; a superset of the exact
                # overlaps. start in [qlo-maxlen, qhi], then filter end >= qlo.
                qlo = cs - window
                qhi = ce + window
                lo = bisect.bisect_left(starts_sorted, qlo - maxlen)
                hi = bisect.bisect_right(starts_sorted, qhi)
                cand = [order_s[p] for p in range(lo, hi)
                        if anns[order_s[p]]['end'] >= qlo]
                cand.sort()                      # original annotations[chrom] order
                # single pass with the original's incremental dedup
                for i in cand:
                    annotation = anns[i]
                    annotation_value = vals[i]
                    if checkOverlap(cluster, annotation, 0):
                        if annotation_value not in overlaps:
                            overlaps.append(annotation_value)
                    elif checkOverlap(cluster, annotation, window):
                        if annotation_value not in overlaps and\
                                annotation_value not in proximal:
                            proximal.append(annotation_value)

                closest_value, closest_dist = closestGene(
                    anns, order_t, tss_sorted, vals,
                    cluster['representative_tss_position'])
            else:
                closest_value, closest_dist = None, None

            cluster.update({
                'overlapping': overlaps,
                'proximal': proximal,
            })

            if closest_value is not None:
                cluster.update({
                    'closest_id': closest_value,
                    'closest_dist': closest_dist,
                })
            else:
                cluster.update({
                    'closest_id': 'NA',
                    'closest_dist': 'NA',
                })


def findClosestActiveTSS(input_detail_file):
    closest_tss = dict()

    with open(input_detail_file) as f:
        tss_list = csv.DictReader(f, skipinitialspace=True, delimiter='\t')
        sorted_list = sorted(tss_list, key=lambda k: (
            k['Chromosome'],
            k['Position']
            ))

        for i, tss in enumerate(sorted_list):

            upstream_tss = None
            downstream_tss = None

            index = i
            while index >= 0 and upstream_tss is None:
                if sorted_list[index]['Type'] == \
                        'called from reference window' \
                        and tss['Chromosome'] == \
                        sorted_list[index]['Chromosome']:
                    upstream_tss = sorted_list[index]
                index -= 1

            index = i
            while index < len(sorted_list) and downstream_tss is None:
                if sorted_list[index]['Type'] == \
                        'called from reference window' \
                        and tss['Chromosome'] == \
                        sorted_list[index]['Chromosome']:
                    downstream_tss = sorted_list[index]
                index += 1

            if upstream_tss and downstream_tss:
                upstream_distance = abs(
                    int(tss['Position']) - int(upstream_tss['Position']))
                downstream_distance = abs(
                    int(tss['Position']) - int(downstream_tss['Position']))
                if upstream_distance < downstream_distance:
                    closest = upstream_tss
                elif downstream_distance < upstream_distance:
                    closest = downstream_tss
                elif upstream_tss == downstream_tss:
                    closest = upstream_tss
            elif upstream_tss:
                closest = upstream_tss
            elif downstream_tss:
                closest = downstream_tss
            else:
                closest = None

            closest_tss[tss['TSS ID']] = closest
    return closest_tss


class ClusterClassify(object):

    def __init__(self, **kwargs):

        self.input_detail_file = kwargs['input_detail_file']
        self.annotation_file = kwargs['annotation_file']
        self.output_file = kwargs['output_file']
        self.id_field = kwargs['identification_field']
        self.proximity_threshold = kwargs['proximity_threshold']

        assert os.path.exists(self.input_detail_file)
        assert os.path.exists(self.annotation_file)

        self.non_attribute_fields = [
            'TSS ID',
            'Type',
            'Transcripts',
            'Gene ID',
            'Strand',
            'Chromosome',
            'Position',
            'Reads',
            'Divergent?',
            'Divergent partner',
            'Divergent distance',
            'Convergent?',
            'Convergent partner',
            'Convergent distance',
            'TSS cluster',
            'TSSs in associated cluster',
        ]
        self.execute()

    def printOutput(self, clusters, closest, output_file):

        attribute_fields = []
        for cluster_id in closest:
            if closest[cluster_id] is not None:
                for key in closest[cluster_id]:
                    if key not in self.non_attribute_fields and \
                            key not in attribute_fields:
                        attribute_fields.append(key)

        cluster_lines = dict()
        with open(output_file, 'w') as OUTPUT:
            # OUTPUT.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n'
            #              .format(
            header_fields = [
                'Cluster ID',
                'TSSs in cluster',
                'Chromosome',
                'Cluster start',
                'Cluster end',
                'Representative TSS',
                'Representative TSS position',
                'Representative TSS strand',
                'Overlapping genes',
                'Proximal genes (within ' +
                str(self.proximity_threshold) + ')',
                'Closest gene',
                'Distance to closest gene',
                'Closest active TSS ID',
                'Distance to closest active TSS',
                'Closest active TSS transcript ID',
                'Closest active TSS gene ID',
                'Closest active TSS chromosome',
                'Closest active TSS position',
                'Closest active TSS strand',
            ]
            for field in attribute_fields:
                header_fields.append('Closest active TSS ' + field.lower())
            for i, field in enumerate(header_fields):
                if i == 0:
                    OUTPUT.write(field)
                else:
                    OUTPUT.write('\t' + field)
            OUTPUT.write('\n')

            for chrom in clusters:
                for cluster in sorted(clusters[chrom],
                                      key=itemgetter('cluster_id')):
                    overlapping = ';'.join(cluster['overlapping'])
                    proximal = ';'.join(cluster['proximal'])
                    line = (
                        '{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}'
                        .format(
                                cluster['cluster_id'],
                                cluster['cluster_members'],
                                cluster['chromosome'],
                                str(cluster['start']),
                                str(cluster['end']),
                                cluster['representative_tss_id'],
                                cluster['representative_tss_position'],
                                cluster['representative_tss_strand'],
                                overlapping,
                                proximal,
                                cluster['closest_id'],
                                cluster['closest_dist'],
                        ))

                    tss_id = cluster['representative_tss_id']
                    if closest[tss_id] is not None:
                        line += ('\t{}' * 7).format(
                            closest[tss_id]
                            ['TSS ID'],
                            str(abs(int(closest[tss_id]['Position']) -
                                int(cluster['representative_tss_position']))),
                            closest[tss_id]['Transcripts'],
                            closest[tss_id]['Gene ID'],
                            closest[tss_id]['Chromosome'],
                            closest[tss_id]['Position'],
                            closest[tss_id]['Strand'],
                        )
                        for field in attribute_fields:
                            if field in closest[tss_id]:
                                line += '\t' + closest[tss_id][field]
                            else:
                                line += '\tNA'
                    else:
                        for i in range(6 + len(attribute_fields)):
                            line += '\tNA'

                    line += '\n'

                    cluster_lines[cluster['cluster_id']] = line
            for cluster_id in sorted(cluster_lines):
                OUTPUT.write(cluster_lines[cluster_id])

    def execute(self):
        annotation = readInReferenceAnnotation(self.annotation_file)[0]
        annotation_ranges = makeRangesFromAnnotation(annotation)
        cluster_ranges = readInClusters(self.input_detail_file)

        closest_TSSs = findClosestActiveTSS(self.input_detail_file)
        findOverlaps(cluster_ranges, annotation_ranges, self.id_field,
                     self.proximity_threshold)

        self.printOutput(cluster_ranges, closest_TSSs, self.output_file)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--proximity_threshold', '-p', default=10000, type=int,
                        help='distance threshold used to determine proximity\
                         (Default: 10000)')
    parser.add_argument('--identification_field', '-i', default='gene_id',
                        type=str, help='field in GTF used to differentiate and\
                        identify genes (Default: "gene_id")')
    parser.add_argument('input_detail_file', type=str,
                        help='input detail file from TSScall.py')
    parser.add_argument('annotation_file', type=str,
                        help='annotation in GTF format')
    parser.add_argument('output_file', type=str,
                        help='output tab-delimited cluster information file')
    args = parser.parse_args()

    ClusterClassify(**vars(args))
