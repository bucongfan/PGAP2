import logging
import itertools
import os
import bisect
import shlex
import tempfile
import networkx as nx
from collections import defaultdict

from loguru import logger
from tqdm import tqdm
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from Bio.SeqFeature import SeqFeature, FeatureLocation

from pgap2.lib.pangenome import Pangenome
from pgap2.lib.tree import Tree
from pgap2.utils.generate_tree import run_alignment, process_lines
from pgap2.utils.graph_utils import insert_node, merge_node
from pgap2.utils.supply import run_command
from pgap2.utils.supply import tqdm_, sfw

"""
Gene retrieval functions for PGAP2.

This module implements the retrieval of potentially missing genes in PGAP2 based on synteny-aware graph analysis.
When the upstream and downstream neighbors of a gene node are found to be present in other strains but 
the node itself is missing, PGAP2 considers the strain as a candidate for gene loss and attempts retrieval.

The retrieval process uses the longest protein sequence from the missing node as a query, and calls Miniprot 
to align it against the genome of the candidate strain. Retrieved sequences are classified as complete
coding sequences, partial sequences, or potential pseudogenes.

PGAP2 then evaluates each candidate based on multiple criteria—including sequence identity, overlap with existing genes, 
and physical distance to neighboring genes—to decide whether the candidate should be inserted as a new node 
in the graph.

input:
- G: NetworkX graph representing the pangenome.
- pg: Pangenome object containing strain and gene information.
- tree: Identity tree of the genes.

intermediate steps:
- query_fa: FASTA file containing query sequences.
- ref_fa: FASTA file containing reference sequences.
- ref_mpi: MPI file for reference sequences.
- out_paf: Output PAF file after alignment.

output:
- G: Updated NetworkX graph with retrieved genes.
- pg: Updated Pangenome object with new genes.
- tree: Updated identity tree with new genes.
- need_realign_root: Set of roots that need to be realigned after gene retrieval.
"""


def set_logger(logger_):
    global logger
    logger = logger_


def classify_retrieved_sequence(seq, gcode):
    """Return (status, protein) for the retrieved interval in coding orientation."""
    seq = Seq(seq).upper()
    codon_table = CodonTable.unambiguous_dna_by_id[gcode]
    complete_length = len(seq) - len(seq) % 3
    # A trailing incomplete codon alone is not evidence of a pseudogene.
    protein = seq[:complete_length].translate(table=gcode)
    has_terminal_stop = (complete_length == len(seq)
                         and str(seq[-3:]) in codon_table.stop_codons)
    # A stop followed by leftover bases is internal, even if it is the last amino acid.
    internal_protein = protein[:-1] if complete_length == len(seq) else protein
    if '*' in internal_protein:
        return 'pseudo', protein
    if (len(seq) >= 6 and has_terminal_stop
            and str(seq[:3]) in codon_table.start_codons and 'X' not in protein):
        return 'coding', protein
    return 'partial', protein


def find_nearest_numbers(array, target):
    if len(array) < 2:
        return (array[0], array[0])

    index = bisect.bisect_left(array, target)
    if index == 0:
        return array[0], array[1]
    if index == len(array):
        return array[-2], array[-1]
    before = array[index - 1]
    after = array[index]

    return (before, after)


def retrieve_from_paf(fpaf, min_overlap_bp=1):
    """
    Read miniprot PAF and return dict[contig][query] -> {...}

    filter out overlapping sections on the same contig and retain the one with the higher score

    Parameters
    ----------
    fpaf : str
        PAF file path

    min_overlap_bp : int, optional
        Minimum overlap in base pairs to consider for deduplication, by default 1

    Returns
    -------
    dict
        {contig: {query: {...}}}
    """

    keep = {}  # {contig: [{record dict}, ...]}
    with open(fpaf) as fh:
        for line in fh:
            if not line.strip():
                continue
            split_list = line.rstrip('\n').split('\t')

            query = split_list[0]
            strand = 1 if split_list[4] == '+' else -1
            contig = split_list[5]
            t_start = int(split_list[7])
            t_end = int(split_list[8])
            matches = int(split_list[9])
            block = int(split_list[10])

            # get score, cigar, and identity
            score = None
            cigar = ''
            for f in split_list[12:]:
                if f.startswith('AS:i:'):
                    score = int(f.split(':')[-1])
                elif f.startswith('cg:Z:'):
                    cigar = f
            if not cigar and len(split_list) > 19:
                cigar = split_list[19]
            if score is None:
                raise ValueError(
                    f"PAF line {line.strip()} does not contain AS:i: score."
                )

            # Both counts are in nucleotide units in miniprot PAF.
            identity = round(matches / block, 5)

            rec = dict(q=query, start=t_start, end=t_end,
                       score=score, identity=identity,
                       cigar=cigar,
                       strand=strand)

            # deduplication
            if contig not in keep:
                keep[contig] = [rec]
                continue

            overlap_found = False
            for idx, old in enumerate(keep[contig]):
                ov_len = min(t_end, old['end']) - max(t_start, old['start'])
                if ov_len >= min_overlap_bp:
                    overlap_found = True
                    logger.debug(
                        f"Found overlap on {contig}:{t_start}-{t_end} with existing {old['q']} ({old['start']}-{old['end']})"
                    )
                    better = False
                    if score > old['score']:
                        better = True
                    elif score == old['score']:
                        if identity > old['identity']:
                            better = True
                        elif identity == old['identity']:
                            if block > (old['end'] - old['start']):
                                better = True

                    if better:
                        logger.debug(
                            f"Replace overlap on {contig}:{old['start']}-{old['end']} "
                            f"(query {old['q']}) with better hit {query}"
                        )
                        keep[contig][idx] = rec
                    break

            if not overlap_found:
                keep[contig].append(rec)

    result = {}
    for ctg, lst in keep.items():
        result[ctg] = {}
        for r in lst:
            q = r['q']
            cand = {
                'cigar': r['cigar'],
                'identity': r['identity'],
                'score': r['score'],
                'loc': {'start': r['start'],
                        'end': r['end'],
                        'strand': r['strand']}
            }
            if q in result[ctg]:
                prev = result[ctg][q]
                prev_span = prev['loc']['end'] - prev['loc']['start']
                cur_span = r['end'] - r['start']
                if (r['score'], r['identity'], cur_span) <= (prev['score'], prev['identity'], prev_span):
                    continue
            result[ctg][q] = cand
    return result


def merge_sorted_lists(a, b):
    result = []
    i = j = 0
    while i < len(a) and j < len(b):
        if a[i] <= b[j]:
            result.append(a[i])
            i += 1
        else:
            result.append(b[j])
            j += 1
    result.extend(a[i:])
    result.extend(b[j:])
    return result


def realign_parser(outdir, evalue, aligner, mcxdeblast, mcl, ID, LD, AL, AS, threads=1, attribution: dict = {}):

    alignment_result = run_alignment(
        input_file=f'{outdir}/seq.fa', outdir=outdir, threads=threads, evalue=evalue, aligner=aligner)

    filtered_alignment_result = f'{outdir}/{aligner}.filtered.result'

    edges = []
    with open(alignment_result, 'r') as f, open(filtered_alignment_result, 'w') as out_f:
        lines = []
        for line in f:
            if not line.strip():
                continue
            query, subject = line.strip().split('\t')[:2]
            if attribution[query] != attribution[subject]:
                continue
            lines.append(line)

        filtered_lines = process_lines(ID=ID, LD=LD,
                                       AL=AL, AS=AS, lines=lines)
        out_f.writelines(filtered_lines[0])
        edges = filtered_lines[1]
    if edges:
        edges_dict = dict(((x, y), v) for x, y, v in edges)
        mcl_result = f'{outdir}/mcl.result'
        fd, mcl_abc = tempfile.mkstemp(
            prefix='.pgap2_mcl_', suffix='.abc', dir=outdir)
        os.close(fd)
        filtered_edges = set()
        safe_filtered = shlex.quote(filtered_alignment_result)
        safe_abc = shlex.quote(mcl_abc)
        safe_mcl_result = shlex.quote(mcl_result)
        try:
            run_command(
                f"{mcxdeblast} -m9 --score r --line-mode=abc {safe_filtered} > {safe_abc} 2>/dev/null")
            run_command(
                f"{mcl} {safe_abc} --abc -I 1.5 -te 1 -o {safe_mcl_result} >/dev/null 2>&1")
        finally:
            if os.path.exists(mcl_abc):
                os.remove(mcl_abc)
        with open(mcl_result, 'r') as mcl_f:
            for mcl_line in mcl_f:
                mcl_line = mcl_line.strip()
                if not mcl_line:
                    continue
                nodes = mcl_line.split()
                for a, b in itertools.combinations(nodes, 2):
                    if (a, b) in edges_dict:
                        filtered_edges.add((a, b, edges_dict[(a, b)]))
                        del edges_dict[(a, b)]
                    elif (b, a) in edges_dict:
                        filtered_edges.add((b, a, edges_dict[(b, a)]))
                        del edges_dict[(b, a)]

        return filtered_edges, edges_dict
    else:
        logger.debug(
            f'No edges found in {outdir}, skipping re-alignment for this cluster.')
        return None, None


def realign(pg: Pangenome, tree: Tree, outdir, need_realign_root: set):
    logger.info('Dumping query sequences...')
    exitst_file_flag = False
    with open(f'{outdir}/seq.fa', 'w') as fh:
        for root in tqdm(list(need_realign_root), desc=tqdm_.step(8), unit='group', disable=pg.disable_tqdm):
            nodes = tree.root_leaf[root]
            if len(nodes) <= 1:
                logger.debug(
                    f'Only one node ({nodes}) in the cluster {root}, skipping re-alignment.')
                need_realign_root.remove(root)
                continue
            for node in nodes:
                seq_key = node.split('_')[1] if '_' in node else node
                if seq_key in pg.nucl_fa:
                    exitst_file_flag = True
                    nucl_seq = Seq(str(pg.nucl_fa[seq_key]))
                    complete_length = len(nucl_seq) - len(nucl_seq) % 3
                    prot = nucl_seq[:complete_length].translate(table=pg.gcode)
                    fh.write(f'>{node}\n{prot}\n')
    if exitst_file_flag:
        logger.info('Re-aligning sequences to update the identity network...')
        edges, notused_edges = realign_parser(outdir=outdir, evalue=pg.evalue, aligner=pg.aligner, mcxdeblast=sfw.mcxdeblast,
                                              mcl=sfw.mcl, ID=pg.para_id, LD=pg.LD, AL=pg.AL, AS=pg.AS, threads=pg.threads, attribution=tree.leaf_root)
        if edges is not None:
            for node_a, node_b, weight in edges:
                assert tree.distance_graph.has_node(
                    node_a), f'Node {node_a} not found in the distance graph.'
                assert tree.distance_graph.has_node(
                    node_b), f'Node {node_b} not found in the distance graph.'
                tree.distance_graph.add_edge(node_a, node_b, weight=weight)
                tree.raw_distance_graph.add_edge(node_a, node_b, weight=weight)
            for (node_a, node_b), weight in notused_edges.items():
                assert tree.raw_distance_graph.has_node(
                    node_a), f'Node {node_a} not found in the distance graph.'
                assert tree.raw_distance_graph.has_node(
                    node_b), f'Node {node_b} not found in the distance graph.'
                tree.raw_distance_graph.add_edge(node_a, node_b, weight=weight)
    else:
        logger.warning(
            f'There is no gene alignment available, skipping re-alignment.')
    return pg, tree


def retrieve_gene(G: nx.Graph, pg: Pangenome, tree: Tree):
    G, pg, tree, need_realign_root = retrieve_gene_from_genome(
        G, pg, tree)
    outdir = f"{pg.outdir}/retrieve_gene"
    os.makedirs(outdir, exist_ok=True)
    pg, tree = realign(pg, tree, outdir, need_realign_root)

    tree.update_distance_matrix()

    return G, pg, tree


def retrieve_gene_from_genome(G: nx.Graph, pg: Pangenome, tree: Tree):

    fh_annot = open(f'{pg.outdir}/total.involved_retrieved_annot.tsv', 'w')
    member2leaf = {}
    for node in G.nodes():
        for member in G.nodes[node]['members']:
            member2leaf[member] = node

    # Track the next unused integer gene index per strain:contig so retrieved
    # genes can never collide with existing CDS or previously retrieved nodes.
    contig_next_idx = defaultdict(int)
    for key_source in (pg.annot, member2leaf, G.nodes, tree.member_leaf):
        for key in key_source:
            if not isinstance(key, str):
                continue
            parts = key.split(':')
            if len(parts) == 3 and parts[2].isdigit():
                ckey = f'{parts[0]}:{parts[1]}'
                nxt = int(parts[2]) + 1
                if nxt > contig_next_idx[ckey]:
                    contig_next_idx[ckey] = nxt
    need_retrieve = defaultdict(list)
    need_retrieve_count = 0
    for node in G.nodes():
        for neigh in G.neighbors(node):
            # node need to retrieve
            for need_retrieve_strain in (G.nodes[neigh]['strains']-G.nodes[node]['strains']):
                need_retrieve_count += 1
                need_retrieve[need_retrieve_strain].append(node)

    logger.info(
        f'There are a total of {need_retrieve_count} nodes with possibilities to retrieve.')
    i = 0

    bar = tqdm(total=len(need_retrieve), desc=tqdm_.step(
        7), unit='strain ', disable=pg.disable_tqdm)
    maxlen_map = {}
    need_realign_root = set()
    logger.info(
        f'Extract sequences from {len(need_retrieve)} strains for retrieval.')
    for strain in need_retrieve:
        logger.debug(
            f'Retrieving {len(need_retrieve[strain])} genes for strain {strain}...')
        bar.update()
        strain_seq_dict = {}
        dir_index = int(strain)//1000
        query_fa = f'{pg.outdir}/genome_index/{dir_index}/{strain}/query.fa'
        ref_fa = f'{pg.outdir}/genome_index/{dir_index}/{strain}/ref.fa'
        ref_mpi = f'{pg.outdir}/genome_index/{dir_index}/{strain}/ref.mpi'
        out_paf = f'{pg.outdir}/genome_index/{dir_index}/{strain}/out.paf'
        # the retrieved node want to merge to this node
        strain_repre_member2node = {}
        retrieved_set = getattr(tree, 'retrieved_genes', set()) or set()
        for node in need_retrieve[strain]:
            if not G.has_node(node):
                continue
            max_len = 0
            repre_member = None
            if node in maxlen_map:
                repre_member = maxlen_map[node]
            else:
                # Only original annotated members exist in pg.prot_file for seqtk subseq.
                for member in sorted(G.nodes[node]['members']):
                    if member in retrieved_set:
                        continue
                    if member in pg.annot and pg.annot[member]['len'] > max_len:
                        max_len = pg.annot[member]['len']
                        repre_member = member
                maxlen_map[node] = repre_member
            if repre_member is not None:
                strain_repre_member2node[repre_member] = node
        if not strain_repre_member2node:
            continue
        repre_member2node = strain_repre_member2node

        if os.path.exists(ref_fa) and os.path.getsize(ref_fa) == 0 and not os.path.exists(ref_mpi):
            logger.warning(
                f'Skipping retrieval for strain {strain}: reference genome {ref_fa} is empty.')
            continue

        with tempfile.NamedTemporaryFile(mode='w') as temp_file:
            for repre_member in repre_member2node.keys():
                temp_file.write(f'{repre_member}\n')
            temp_file.flush()
            run_command(
                f'{sfw.seqtk} subseq {shlex.quote(pg.prot_file)} {shlex.quote(temp_file.name)} >{shlex.quote(query_fa)}')
        logger.debug(f'Running and parsing miniprot for strain {strain}...')
        run_command(
            f'{sfw.miniprot} -t {pg.threads} -N 1 -S {shlex.quote(ref_mpi)} {shlex.quote(query_fa)} >{shlex.quote(out_paf)}')
        need_retrieve_node = retrieve_from_paf(fpaf=out_paf)

        has_rank_entries = hasattr(pg, 'gene_rank_entries') and bool(pg.gene_rank_entries)
        for contig in need_retrieve_node:
            retrieved_node = set()
            contig_retrieved_coords = {}
            contig_key = f'{strain}:{contig}'
            gene_rank_plus = pg.gene_rank[contig_key][0]
            gene_rank_minus = pg.gene_rank[contig_key][1]
            gene_rank_all = merge_sorted_lists(gene_rank_plus, gene_rank_minus)
            gene_num = len(gene_rank_plus) + len(gene_rank_minus)
            rank_entries_plus = pg.gene_rank_entries[contig_key][0] if has_rank_entries and contig_key in pg.gene_rank_entries else None
            rank_entries_minus = pg.gene_rank_entries[contig_key][1] if has_rank_entries and contig_key in pg.gene_rank_entries else None
            orig_starts_for_tree = (
                pg.contig_orig_starts[contig_key]
                if hasattr(pg, 'contig_orig_starts') and contig_key in pg.contig_orig_starts
                else gene_rank_all
            )
            next_idx = max(gene_num, contig_next_idx[contig_key])
            for j, repre_member in enumerate(need_retrieve_node[contig]):
                expect_node = repre_member2node[repre_member]
                # may happen when the node is already merged
                if not G.has_node(expect_node):
                    continue
                if expect_node in retrieved_node:
                    continue
                identity = need_retrieve_node[contig][repre_member]['identity']
                cigar = need_retrieve_node[contig][repre_member]['cigar']
                loc = need_retrieve_node[contig][repre_member]['loc']
                start = loc['start']
                end = loc['end']
                strand = loc['strand']

                if identity < pg.para_id:
                    continue

                if gene_num <= 1:
                    continue

                # check if the gene has been retrieved
                gene_rank = gene_rank_plus if strand == 1 else gene_rank_minus
                rank_entries = rank_entries_plus if strand == 1 else rank_entries_minus
                if not gene_rank:
                    logger.warning(
                        f'PGAP2 cannot retrieve genes from {strain}:{contig} because no useful synteny information is available.')
                    continue
                if (start in gene_rank) or (end in gene_rank):
                    logger.trace(
                        f'Retrieved gene ({loc}) overlaps existing CDS, skip.')
                    continue
                else:
                    before_s, after_s = find_nearest_numbers(
                        gene_rank, start)
                    before_s2, after_s2 = find_nearest_numbers(gene_rank, end)

                    if (before_s, after_s) != (before_s2, after_s2):
                        logger.trace(
                            f'Retrieved gene ({loc}) overlaps existing CDS, skip.')
                        continue

                if rank_entries and len(rank_entries) == len(gene_rank):
                    if end < gene_rank[0]:
                        before_gene = after_gene = rank_entries[0][1]
                        before_s = after_s = rank_entries[0][0]
                    elif start > gene_rank[-1]:
                        before_gene = after_gene = rank_entries[-1][1]
                        before_s = after_s = rank_entries[-1][0]
                    else:
                        idx_pos = bisect.bisect_left(gene_rank, start)
                        before_gene = rank_entries[idx_pos - 1][1]
                        after_gene = rank_entries[idx_pos][1]
                else:
                    # Fallback when pg.gene_rank was populated manually without gene_rank_entries.
                    if end < gene_rank[0]:
                        first_s = gene_rank[0]
                        before_gene = after_gene = f'{strain}:{contig}:{gene_rank_all.index(first_s)}'
                        before_s = after_s = first_s
                    elif start > gene_rank[-1]:
                        last_s = gene_rank[-1]
                        before_gene = after_gene = f'{strain}:{contig}:{gene_rank_all.index(last_s)}'
                        before_s = after_s = last_s
                    else:
                        before_gene = f'{strain}:{contig}:{gene_rank_all.index(before_s)}'
                        after_gene = f'{strain}:{contig}:{gene_rank_all.index(after_s)}'

                if before_gene not in pg.annot or after_gene not in pg.annot:
                    continue
                if before_gene not in member2leaf or after_gene not in member2leaf:
                    continue
                if end < gene_rank[0]:
                    # Upstream of the first annotated CDS on this strand; no overlap with it
                    pass
                elif start > gene_rank[-1]:
                    # Downstream of the last annotated CDS on this strand; check overlap with last gene
                    after_e = after_s + pg.annot[after_gene]['len']*3+3
                    if after_e >= start:
                        logger.trace(
                            f'Retrived gene ({loc})) has overlap with exists coding gene, skip it.')
                        continue
                else:
                    before_e = before_s + pg.annot[before_gene]['len']*3+3
                    if before_e >= start:
                        logger.trace(
                            f'Retrived gene ({loc})) has overlap with exists coding gene, skip it.')
                        continue

                before_node = member2leaf[before_gene]
                after_node = member2leaf[after_gene]

                if not G.has_node(before_node) or not G.has_node(after_node):
                    # this gene has been merged baited by other strain's gene
                    continue

                while True:
                    assumed_gene = f'{contig_key}:{next_idx}'
                    next_idx += 1
                    if (assumed_gene not in pg.annot
                            and assumed_gene not in member2leaf
                            and not G.has_node(assumed_gene)
                            and assumed_gene not in tree.member_leaf):
                        break
                contig_next_idx[contig_key] = next_idx

                G = insert_node(G, before_node,
                                after_node,
                                (assumed_gene,
                                    {
                                        'mci': identity,
                                        'uni': identity,
                                        'length': 1,  # never used retrieved gene to be the representative
                                        'members': [assumed_gene],
                                        'strains': set([strain]), 'has_para': False,
                                        'has_new': True,
                                        'repre_nodes': [assumed_gene],
                                    }
                                 ))

                if identity > pg.orth_id and strain not in G.nodes[expect_node]['strains']:
                    G = merge_node(
                        G, pg, tree, [expect_node, assumed_gene], target=expect_node)
                    tree.update_removed_nodes(assumed_gene)

                i += 1
                retrieve_gene_name = f'retrieve_{i}'
                retrieved_node.add(expect_node)
                if '_' in expect_node:
                    expect_node_name = pg.annot[expect_node.split('_')[
                        1]]['id']
                else:
                    expect_node_name = pg.annot[expect_node]['id']
                if not strain_seq_dict:
                    strain_seq_dict = SeqIO.to_dict(
                        SeqIO.parse(ref_fa, 'fasta'))
                feature = SeqFeature(FeatureLocation(
                    start=start, end=end, strand=loc['strand']), type="CDS", id=retrieve_gene_name)
                seq = feature.extract(strain_seq_dict[contig].seq)
                status, prot = classify_retrieved_sequence(seq, pg.gcode)
                gene_product = f'{status}|{identity}|{cigar}'
                if status == 'pseudo':
                    tree.pseudo_root_leaf[tree.leaf_root[expect_node]].add(
                        assumed_gene)
                else:
                    pg.nucl_fa[assumed_gene] = str(seq)
                    need_realign_root.add(tree.leaf_root[expect_node])
                    tree.root_leaf[tree.leaf_root[expect_node]].add(
                        assumed_gene)

                contig_name = pg.annot_contig_map[f'{strain}:{contig}']
                strain_name = pg.strain_dict[strain].strain_name
                # Match Biopython 0-based half-open [start:end) coordinates used in total.involved_annot.tsv
                location = f"[{start}:{end}]({'+' if strand == 1 else '-'})"
                fh_annot.write(
                    f'#{assumed_gene}\t{strain_name}\t{contig_name}\t{location}\t{len(prot)}\t{retrieve_gene_name}\t{expect_node_name}\t{gene_product}\t{seq}\t{prot}\n')
                pg.annot[assumed_gene] = {'id': retrieve_gene_name, 'name': expect_node_name, 'product': gene_product,
                                          'len': len(prot), 'strand': '+' if strand == 1 else '-'}
                logger.debug(
                    f'Retrieved {retrieve_gene_name} in {loc} with identity {identity}, and merged to {expect_node_name}.')
                tree.distance_graph.add_node(assumed_gene)
                tree.distance_graph.add_edge(
                    assumed_gene, expect_node, weight=identity)
                tree.raw_distance_graph.add_node(assumed_gene)
                tree.raw_distance_graph.add_edge(
                    assumed_gene, expect_node, weight=identity)
                tree.leaf_member[assumed_gene] = set([assumed_gene])
                tree.member_leaf[assumed_gene] = assumed_gene
                tree.leaf_root[assumed_gene] = tree.leaf_root[expect_node]
                tree.leaf_member_strains[assumed_gene] = set([strain])
                contig_retrieved_coords[assumed_gene] = start

            if contig_retrieved_coords:
                tree.register_retrieved_genes(
                    contig_key, contig_retrieved_coords, orig_starts_for_tree)

    fh_annot.close()
    logger.info(
        f'A total of {i} genes were found, involving {len(need_realign_root)} clusters that need to be realigned.')
    return G, pg, tree, need_realign_root
