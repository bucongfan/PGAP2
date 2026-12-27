import edlib
import shlex
import argparse
import itertools
import networkx as nx
import numpy as np
import pandas as pd

from math import ceil
from Bio.Seq import Seq
from loguru import logger
from collections import defaultdict

from pgap2.lib.tree import Tree
from pgap2.lib.pangenome import Pangenome
from pgap2.utils.supply import run_command

"""
Functions for handling pan-genome analysis.
Any relevant reused functions for analysis should be added here.
"""


def check_min_falen(value):
    ivalue = int(value)
    if ivalue < 11:
        raise argparse.ArgumentTypeError(
            f"Minimum value for --min_falen is 11, but got {ivalue}")
    return ivalue


def is_numeric_pd(pav: pd.DataFrame):
    has_value = False
    for value in pav.values.flatten():
        if pd.isna(value):
            continue
        if isinstance(value, str):
            stripped = value.strip()
            if not stripped:
                # Whitespace-only cells represent missing values in user-edited tables
                continue
            if '_' in stripped or ';' in stripped:
                return False
            value = stripped
        try:
            num = float(pd.to_numeric(value))
            if not np.isfinite(num):
                return False
            has_value = True
        except (ValueError, TypeError) as e:
            logger.debug(f"ValueError encountered: {e}")
            return False
    return has_value


def detect_separator(filename):
    with open(filename, 'r') as file:
        lines = file.readlines()
        possible_seps = [',', '\t']
        sep_counts = {sep: lines[0].count(
            sep) for sep in possible_seps}
        # Count occurrences of each separator in the first line
        separator = max(sep_counts, key=sep_counts.get)
        if separator == '\t':
            logger.info(f'The separator of the file is [table].')
        elif separator == ',':
            logger.info(f'The separator of the file is [comma].')
        if sep_counts[separator] == 0:
            logger.error('The separator of the file is not found.')
            raise ValueError('The separator of the file is not found.')
    return separator


def check_gcode(value):
    # define a mapping of valid genetic codes
    VALID_GCODES_MAP = {
        1: "The Standard Code",
        2: "The Vertebrate Mitochondrial Code",
        3: "The Yeast Mitochondrial Code",
        4: "The Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code",
        5: "The Invertebrate Mitochondrial Code",
        6: "The Ciliate, Dasycladacean and Hexamita Nuclear Code",
        9: "The Echinoderm and Flatworm Mitochondrial Code",
        10: "The Euplotid Nuclear Code",
        11: "The Bacterial, Archaeal and Plant Plastid Code",
        12: "The Alternative Yeast Nuclear Code",
        13: "The Ascidian Mitochondrial Code",
        14: "The Alternative Flatworm Mitochondrial Code",
        15: "Blepharisma Nuclear Code",
        16: "Chlorophycean Mitochondrial Code",
        21: "Trematode Mitochondrial Code",
        22: "Scenedesmus obliquus Mitochondrial Code",
        23: "Thraustochytrium Mitochondrial Code",
        24: "Rhabdopleuridae Mitochondrial Code",
        25: "Candidate Division SR1 and Gracilibacteria Code",
        26: "Pachysolen tannophilus Nuclear Code",
        29: "Mesodinium Nuclear Code",
        30: "Peritrich Nuclear Code",
        32: "Balanophoraceae Plastid Code",
        33: "Cephalodiscidae Mitochondrial UAA-Tyr Code"
    }

    ivalue = int(value)

    if ivalue not in VALID_GCODES_MAP:
        valid_gcodes_str = '\n'.join(
            f"\t\t{code}: {name}" for code, name in VALID_GCODES_MAP.items())
        raise argparse.ArgumentTypeError(
            f"Invalid genetic code {ivalue}. Valid codes are:\n{valid_gcodes_str}"
        )
    return ivalue


def bbh_check(pg: Pangenome, tree: Tree, para_clust_a, para_clust_b):
    need_merge = False
    clust_a_mem = tree.leaf_member[para_clust_a]
    clust_b_mem = tree.leaf_member[para_clust_b]
    clust_a_strains = tree.leaf_member_strains[para_clust_a]
    clust_b_strains = tree.leaf_member_strains[para_clust_b]
    overlap_strains = clust_a_strains.intersection(clust_b_strains)

    clust_a_by_strain = defaultdict(list)
    for each_gene in clust_a_mem:
        if (strain_index := int(each_gene.split(':')[0])) in overlap_strains:
            clust_a_by_strain[strain_index].append(each_gene)

    clust_b_by_strain = defaultdict(list)
    for each_gene in clust_b_mem:
        if (strain_index := int(each_gene.split(':')[0])) in overlap_strains:
            clust_b_by_strain[strain_index].append(each_gene)

    best_para_id = 0
    best_overlap_pair = []
    overlap_repre_gen = (
        (a, b)
        for strain_index in overlap_strains
        for a, b in itertools.product(
            clust_a_by_strain[strain_index], clust_b_by_strain[strain_index])
        if a != b and a in pg.nucl_fa and b in pg.nucl_fa
    )
    for a, b in overlap_repre_gen:
        a, b, this_pwid = get_identity_with_name(
            a, b, str(pg.nucl_fa[a]), str(pg.nucl_fa[b]))
        if this_pwid >= pg.dup_id:
            need_merge = True
            best_para_id = this_pwid
            break
        else:
            if this_pwid > best_para_id:
                best_para_id = this_pwid
                best_overlap_pair = [a, b]
    if best_para_id < pg.orth_id:
        need_merge = False
    else:
        if not need_merge:
            bbh_dict = {key: [item for item in (
                clust_b_mem if key in clust_b_mem
                else clust_a_mem) if item != key and item in pg.nucl_fa]
                for key in best_overlap_pair}
            bbh_dict_gen = (
                (key, value) for key, value_list in bbh_dict.items() for value in value_list)
            event_flag = False
            for a, b in bbh_dict_gen:
                this_pwid = get_identity(str(pg.nucl_fa[a]), str(pg.nucl_fa[b]))
                if this_pwid > best_para_id:
                    event_flag = True
                    break
            if event_flag:
                need_merge = False
            else:
                need_merge = True

    return need_merge


def calculate_pwid(sA, sB, nucl=True):
    '''
    Will only used in --acurate/-a to calculate the pairwise identity for given sequences.
    Uses edlib to calculate the pairwise identity.
    Although his description of identity is different from that of diamond, in the accurate mode, all sequences are compared at the same level
    '''
    if nucl:
        additional_equalities = [
            ('A', 'N'), ('C', 'N'), ('G', 'N'), ('T', 'N')]
    else:
        additional_equalities = [('*', 'X'), ('A', 'X'), ('C', 'X'), ('B', 'X'),
                                 ('E', 'X'), ('D', 'X'), ('G', 'X'), ('F', 'X'),
                                 ('I', 'X'), ('H', 'X'), ('K', 'X'), ('M', 'X'),
                                 ('L', 'X'), ('N', 'X'), ('Q', 'X'), ('P', 'X'),
                                 ('S', 'X'), ('R', 'X'), ('T', 'X'), ('W', 'X'),
                                 ('V', 'X'), ('Y', 'X'), ('X', 'X'), ('Z', 'X'),
                                 ('D', 'B'), ('N', 'B'), ('E', 'Z'), ('Q', 'Z')]
    aln = edlib.align(sA, sB, mode="NW", task='distance', k=int(0.5 *
                      len(sA)), additionalEqualities=additional_equalities)
    if aln['editDistance'] == -1:
        return 0.0
    return 1.0 - aln['editDistance'] / float(len(sB))


def get_identity(seqA, seqB, nucl=True):
    if len(seqA) > len(seqB):
        seqA, seqB = seqB, seqA
    if nucl:
        pwid = max(calculate_pwid(sA, seqB, nucl=True)
                   for sA in [seqA, str(Seq(seqA).reverse_complement())])
    else:
        pwid = calculate_pwid(seqA, seqB, nucl=False)
    return pwid


def get_identity_with_name(conA, conB, seqA, seqB, nucl=True):
    if len(seqA) > len(seqB):
        seqA, seqB = seqB, seqA
    if nucl:
        pwid = max(calculate_pwid(sA, seqB, nucl=True)
                   for sA in [seqA, str(Seq(seqA).reverse_complement())])
    else:
        pwid = calculate_pwid(seqA, seqB, nucl=False)
    return ((conA, conB, pwid))


def find_final_node(node, mapping):
    # If the node points to itself, it is returned
    while mapping[node] != node:
        node = mapping[node]
    return node


def get_similarity(conA, conB):
    if 0 in (len(conA), len(conB)):
        return 0
    similarity = len(set(conA).intersection(
        set(conB)))/min(len(conA), len(conB))
    return similarity


def run_mmseq2(data, data_type: str, id: float, coverage: float, outdir: str, threads: int = 8, verbose: bool = False):
    '''
    Deprecated method
    '''

    if data_type == "fasta":
        fa = data
        run_command(
            f'mmseqs createdb --shuffle 1 {shlex.quote(fa)} {shlex.quote(f"{outdir}/seq.db")} -v 0')
        data_index = f'{outdir}/seq.db'
    elif data_type == "index":
        data_index = data
    else:
        raise ValueError(f'ERROR: unsupported data_type {data_type}. Tell me on github')

    run_command(
        f'mmseqs linclust {shlex.quote(data_index)} {shlex.quote(f"{outdir}/seq.clst")} {shlex.quote(f"{outdir}/tmp")} --min-seq-id {id} -c 0 --threads {threads} --kmer-per-seq 20 -v 0')
    run_command(
        f'mmseqs createtsv --first-seq-as-repr 1 {shlex.quote(data_index)} {shlex.quote(data_index)} {shlex.quote(f"{outdir}/seq.clst")} {shlex.quote(f"{outdir}/this_clust.tab")}')
    run_command(
        f'mmseqs createsubdb {shlex.quote(f"{outdir}/seq.clst")} {shlex.quote(data_index)} {shlex.quote(f"{outdir}/seq.clst.rep")}')

    mydict = {}
    with open(f'{outdir}/this_clust.tab') as fh:
        for line in fh:
            group, header = line.strip().split('\t')
            if group not in mydict:
                mydict[group] = []
            mydict[group].append(header)
    return mydict, f'{outdir}/seq.clst.rep'


def find_mci(tree: Tree, G: nx.Graph, node):
    this_mci = None
    try:
        this_mci = G.nodes[node]['mci']
    except:
        if tree.has_node(node):
            this_mci = tree.nodes[node]['mci']
    assert this_mci is not None, logger.error(f'No MCI for {node}')
    return this_mci


def insert_node(G, before, after, node):
    assert G.has_node(before), f"Error, could not find {before} in G"
    assert G.has_node(after), f"Error, could not find {after} in G"
    G.add_nodes_from([node])
    G.add_edges_from([(before, node[0]), (after, node[0])])
    return G


def find_duplicates(input_list):
    # Find duplicates in a list
    seen = set()
    duplicates = set()

    for item in input_list:
        if item in seen:
            duplicates.add(item)
        else:
            seen.add(item)

    return set(duplicates)


def gen_node_iterables(G, nodes, attr):
    for n in nodes:
        yield G.nodes[n][attr]


def merge_value_from_nodes(G, nodes, attr, dedup=True):
    value = set()
    for f in itertools.chain.from_iterable(gen_node_iterables(G, nodes, attr)):
        value.add(f)
    return value


def test_expect_identity(tree: Tree, G: nx.Graph, u, v, identity):

    max_u = G.nodes[u].get('max_id', None)
    max_v = G.nodes[v].get('max_id', None)
    need_merge = None
    if max_u is None and max_v is None:
        G.nodes[u]['max_id'] = identity
        G.nodes[v]['max_id'] = identity
        need_merge = True
    elif max_u is None:
        if abs(identity - max_v) <= tree.expect_identity:
            new_max = max(max_v, identity)
            G.nodes[u]['max_id'] = new_max
            G.nodes[v]['max_id'] = new_max
            need_merge = True
        else:
            need_merge = False
    elif max_v is None:
        if abs(identity - max_u) <= tree.expect_identity:
            new_max = max(max_u, identity)
            G.nodes[u]['max_id'] = new_max
            G.nodes[v]['max_id'] = new_max
            need_merge = True
        else:
            need_merge = False
    else:
        max_id = max(max_u, max_v)
        if abs(identity - max_id) <= tree.expect_identity:
            new_max = max(max_id, identity)
            G.nodes[u]['max_id'] = new_max
            G.nodes[v]['max_id'] = new_max
            need_merge = True
        else:
            need_merge = False
    if not need_merge:
        logger.trace(
            '[Diversity] reject merge {} and {} -> {}/{}/{}'.format(u, v, identity, max_u, max_v))
    return need_merge


def merge_node(G: nx.Graph, pg, tree: Tree, sources: list, target: str):
    '''
    merge node, from source to target, and its attributions

    Parameters:
    G: network
    pg: Pangenome [used to judge the length of source and target node]
    tree: In order to get the corresponding uni and mci in tree
    sources: node that need to merge
    target: target nood

    Return:
    G
    '''

    sources = set(sources)
    nodes = sources.copy()
    sources.remove(target)

    if tree is None:
        G.nodes[target]['repre_nodes'] = [target]
    else:
        G.nodes[target]['repre_nodes'] = merge_value_from_nodes(
            G, nodes, 'repre_nodes')

    members = merge_value_from_nodes(G, nodes, 'members')
    strains = merge_value_from_nodes(G, nodes, 'strains')

    G.nodes[target]['members'] = members
    G.nodes[target]['strains'] = set(strains)
    G.nodes[target]['has_para'] = True if len(
        members) != len(strains) else False
    # Propagate has_new: if any source node has new genes, the merged node does too
    if 'has_new' in G.nodes[target]:
        G.nodes[target]['has_new'] = any(
            G.nodes[n].get('has_new', False) for n in nodes if G.has_node(n))

    edges = []
    for source in sources:
        for neighbour in list(G.neighbors(source)):
            if neighbour in nodes:
                continue
            if not G.has_edge(target, neighbour):
                edges.append((target, neighbour))
    G.remove_nodes_from(sources)
    G.add_edges_from(edges)
    return G


def shortest_path_length_with_max_length(G, source, target, source_record, depth_limit=20):
    """Return visited adjacency sets and a path, limiting each side separately.

    Keep the original smaller-frontier tie break and per-side cutoff. The
    opposite depth map always contained its root at depth zero, so scanning
    it for a minimum at every vertex did not constrain the combined depth.
    """
    if target == source:
        # Source and target are the same node, return the path with one node
        return source_record, [source]

    Gpred = G.adj  # For undirected graph, both Gpred and Gsucc are G.adj
    Gsucc = G.adj

    # Predecessors and successors in search
    pred = {source: None}  # Track predecessors for the forward search
    succ = {target: None}  # Track successors for the reverse search

    # Initialize fringes
    forward_fringe = [source]
    reverse_fringe = [target]
    forward_depth = reverse_depth = 0

    while forward_fringe and reverse_fringe:
        # Expand the smaller fringe first
        if len(forward_fringe) <= len(reverse_fringe):
            this_level = forward_fringe
            forward_fringe = []

            forward_depth += 1
            if forward_depth > depth_limit:
                return source_record, []

            for v in this_level:
                # Check if v has already been cached
                if v in source_record:
                    source_adjs = source_record[v]
                else:
                    # Cache the neighbors of v for future use
                    source_adjs = set(Gsucc[v])  # Store as a set directly
                    source_record[v] = source_adjs

                for w in source_adjs:
                    if w not in pred:
                        forward_fringe.append(w)
                        pred[w] = v  # Track the predecessor

                    # Check if the forward and reverse fringes meet
                    if w in succ:
                        # Build the path when forward and reverse meet
                        forward_path = []
                        reverse_path = []

                        # Trace the path from source to w
                        current = w
                        while current is not None:
                            forward_path.append(current)
                            current = pred[current]
                        forward_path.reverse()  # We built it backwards, so reverse it

                        # Trace the path from w to target
                        current = succ[w]
                        while current is not None:
                            reverse_path.append(current)
                            current = succ[current]

                        # Combine forward and reverse paths
                        return source_record, forward_path + reverse_path

        else:
            this_level = reverse_fringe
            reverse_fringe = []

            reverse_depth += 1
            if reverse_depth > depth_limit:
                return source_record, []

            for v in this_level:
                # Check if v has already been cached
                if v in source_record:
                    source_adjs = source_record[v]
                else:
                    # Cache the neighbors of v for future use
                    source_adjs = set(Gpred[v])  # Store as a set directly
                    source_record[v] = source_adjs

                for w in source_adjs:
                    if w not in succ:
                        reverse_fringe.append(w)
                        succ[w] = v  # Track the successor

                    # Check if the forward and reverse fringes meet
                    if w in pred:
                        # Build the path when forward and reverse meet
                        forward_path = []
                        reverse_path = []

                        # Trace the path from source to w
                        current = w
                        while current is not None:
                            forward_path.append(current)
                            current = pred[current]
                        forward_path.reverse()  # We built it backwards, so reverse it

                        # Trace the path from w to target
                        current = succ[w]
                        while current is not None:
                            reverse_path.append(current)
                            current = succ[current]

                        # Combine forward and reverse paths
                        return source_record, forward_path + reverse_path

    return source_record, []  # Return empty list if no path found


def test_connectedness(tree: Tree, G: nx.Graph, u, v, sensitivity='moderate'):
    flag = False
    if sensitivity == 'soft':
        flag = True
    else:
        u_repre_nodes = list(G.nodes[u]['repre_nodes'])
        v_repre_nodes = list(G.nodes[v]['repre_nodes'])
        len_u = len(u_repre_nodes)
        len_v = len(v_repre_nodes)

        # for different sensitivity
        if max(len_u, len_v) == 1:
            if tree.distance_graph.has_edge(u_repre_nodes[0], v_repre_nodes[0]):
                flag = True
            else:
                flag = False
        elif sensitivity == 'strict':
            u_indices = [int(tree.matrix_node_map[node])
                         for node in u_repre_nodes]
            v_indices = [int(tree.matrix_node_map[node])
                         for node in v_repre_nodes]
            submatrix = tree.distance_matrix[u_indices, :][:, v_indices]

            # if np.any(submatrix == 0):
            #     flag = False
            # else:
            #     flag = True

            full_size = len(u_repre_nodes) * len(v_repre_nodes)
            if submatrix.size == full_size:
                flag = True
            else:
                flag = False

        elif sensitivity == 'moderate':
            u_indices = [tree.matrix_node_map[node] for node in u_repre_nodes]
            v_indices = [tree.matrix_node_map[node] for node in v_repre_nodes]
            submatrix = tree.distance_matrix[u_indices, :][:, v_indices]
            needed_a = ceil(len(v_repre_nodes) / 2)
            needed_b = ceil(len(u_repre_nodes) / 2)

            # sum of each row, i.e., connections of u nodes
            u_connections = submatrix.sum(axis=1)
            # sum of each column, i.e., connections of v nodes
            v_connections = submatrix.sum(axis=0)

            # Check if there are enough connections
            sufficient_u = np.sum(u_connections >= needed_a)
            sufficient_v = np.sum(v_connections >= needed_b)

            # If there are enough u and v nodes meeting the criteria
            if sufficient_u >= needed_b and sufficient_v >= needed_a:
                flag = True
            else:
                flag = False

        else:
            raise ValueError(
                "Invalid sensitivity level. Choose from 'soft', 'moderate', or 'strict'.")
    if not flag:
        logger.trace(
            '[Connectedness] reject merge {} and {} under the {} sensitivity mode'.format(u, v, sensitivity))
    return flag


def merge_judge(tree: Tree, G: nx.Graph, pg: Pangenome, u, v, identity, context_sim=0, flank=5, sensitivity='moderate'):
    need_merge = False
    need_merge = test_connectedness(tree, G, u, v, sensitivity)
    if need_merge:
        if G.nodes[u]['strains'].intersection(G.nodes[v]['strains']):
            need_merge = test_paralog_bbh(
                G, pg, tree, u, v, context_sim, flank)
    if need_merge:
        # must be the last step of merge judge, because it will change the graph attr max_id
        need_merge = test_expect_identity(tree, G, u, v, identity)
    return need_merge


def get_orth_mci(G: nx.Graph, tree: Tree, clust_a, a):
    lca_inner_a = 0.9
    if len(G.nodes[clust_a]['repre_nodes']) == 1:
        if len(G.nodes[clust_a]['members']) > 1:
            level = set([tree.ortho_para[member]
                        for member in G.nodes[clust_a]['members']])
            if len(level) == 1:
                lca_inner_a = tree.dup_id
            elif len(level) > 1:
                lca_inner_a = tree.orth_id
    else:
        for each_repre in G.nodes[clust_a]['repre_nodes']:
            if each_repre == a:
                continue
            if not tree.leaf_member_strains[each_repre] & tree.leaf_member_strains[a]:
                if tree.distance_graph.has_edge(each_repre, a):
                    this_lca_inner = tree.distance_graph[each_repre][a]['weight']
                    if this_lca_inner > lca_inner_a:
                        lca_inner_a = this_lca_inner
    return lca_inner_a


def test_paralog_bbh(G: nx.Graph, pg: Pangenome, tree: Tree, clust_a, clust_b, context_sim, flank):
    if pg.exhaust_orth:
        return False

    checked_overlap = False
    for a, b in itertools.product(G.nodes[clust_a]['repre_nodes'], G.nodes[clust_b]['repre_nodes']):
        if tree.leaf_member_strains[a] & tree.leaf_member_strains[b]:
            if not tree.distance_graph.has_edge(a, b):
                continue
            checked_overlap = True
            para_id = tree.distance_graph[a][b]['weight']
            clust_a_orth_mci = get_orth_mci(G, tree, clust_a, a)
            clust_b_orth_mci = get_orth_mci(G, tree, clust_b, b)
            pair_merge = para_id >= clust_a_orth_mci or para_id >= clust_b_orth_mci
            if pg.accurate and pair_merge:
                if (a, b) in tree.pan_judge_dict:
                    pair_merge = tree.pan_judge_dict[(a, b)]
                elif (b, a) in tree.pan_judge_dict:
                    pair_merge = tree.pan_judge_dict[(b, a)]
                else:
                    pair_merge = bbh_check(pg, tree, a, b)
                    tree.pan_judge_dict[(a, b)] = pair_merge
            if not pair_merge:
                logger.trace(
                    '[BBH] reject merge {} and {} -> {}/{}/{}'.format(clust_a, clust_b, para_id, clust_a_orth_mci, clust_b_orth_mci))
                return False

    return checked_overlap
