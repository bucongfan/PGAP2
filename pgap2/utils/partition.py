import os
import pickle
import shlex
import tempfile
import argparse
import itertools
from time import monotonic
import numpy as np
import networkx as nx

from tqdm import tqdm
from loguru import logger
from collections import Counter, OrderedDict, defaultdict
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components as ccomps

from pgap2.lib.tree import Tree
from pgap2.lib.basic import Basic
from pgap2.lib.pklcheck import PklCheck
from pgap2.lib.panclust import Panclust
from pgap2.lib.pangenome import Pangenome

from pgap2.utils.supply import sfw, tqdm_
from pgap2.utils.supply import run_command
from pgap2.utils.generate_tree import generate_tree
from pgap2.utils.gene_retriever import retrieve_gene
from pgap2.utils.arrangement_detector import merge_by_synteny
from pgap2.utils.data_loader import (
    file_parser, filter_file_dict, fingerprint_file_dict, get_file_dict,
    normalize_file_dict, project_output_fingerprints, rebind_cached_project,
)
from pgap2.utils.graph_utils import merge_node, shortest_path_length_with_max_length, get_similarity, merge_judge, find_final_node

"""
main function for partitioning pangenome data into clusters based on identity and synteny.
This module provides functions to generate a network of genes, classify paralogs, and select representative nodes based on gene identity and synteny.

input:
- G: Gene network graph, edge is gene distance.
- tree: identity tree of the genes.
- pg: Pangenome object containing strain and gene information.

output:
- total.involved_annot.tsv: gene annotation information of each cluster
- total.involved_prot.fa: all protein sequences involved in this analysis
- pgap2.partition.summary_statistics.txt: Pan-group statistic result
- pgap2.partition.gene_content.detail.tsv: Partitioning result with annotation information
- pgap2.partition.gene_content.pav: Presence-Absence Variation Matrix
- pgap2.partition.gene_content.csv: gene content of each cluster
- pgap2.partition.map.gml: Graph of pangenome
- basic.pkl: Binary file recorded necessary parameters and file paths used to quick downstream analysis
- partition.log: Running log

"""


def select_repre_node(G: nx.Graph, tree: Tree, each_gene, para_repre, para_context, guide_dict: dict = None):
    # Select the representative node for each gene based on the context similarity
    # Guide shortcut: if guide_dict is provided and the gene is an old gene,
    # prefer the representative that was in the same cluster in the previous run.
    if guide_dict and each_gene in guide_dict:
        gene_cluster = guide_dict[each_gene]
        guided_repre = [
            r for r in para_repre if r in guide_dict and guide_dict[r] == gene_cluster]
        if len(guided_repre) == 1:
            logger.debug(
                f'Guide dict suggests {guided_repre[0]} as the representative for {each_gene}')
            return guided_repre[0]
        elif len(guided_repre) > 1:
            logger.debug(
                f'Guide dict has multiple candidates {guided_repre} for {each_gene}, SKIP guide for this gene')
            # # Multiple candidates from the same old cluster — pick the largest
            # repre_with_max_len = max(
            #     tmp_len := {k: G.nodes[k]['length'] for k in guided_repre}, key=tmp_len.get)
            # logger.info(
            #     f'Guide dict has multiple candidates {guided_repre} for {each_gene}, choose {repre_with_max_len} based on length')
            # return repre_with_max_len
        # If no guided match, fall through to normal logic

    child_context = para_context[each_gene]
    max_similarity = 0
    # max_repre = None
    max_pool = []
    for each_repre in para_repre:
        repre_context = para_context[each_repre]
        similarity = get_similarity(
            child_context, repre_context)
        if similarity > max_similarity:
            max_pool = [each_repre]
            max_similarity = similarity
            # max_repre = each_repre
        elif similarity == max_similarity:
            max_pool.append(each_repre)
        if similarity >= 1:
            max_pool = [each_repre]
            break

    if len(max_pool) == 1:
        return max_pool[0]
    elif len(max_pool) > 1:  # multiple representatives has similar context
        clust_099 = tree.ortho_para[each_gene]
        for each_repre in max_pool:
            clust_099_ref = tree.ortho_para[each_repre]
            if clust_099 == clust_099_ref:
                return each_repre
        # Choose the largest one (deterministic tie-break by node ID)
        repre_with_max_len = min(
            max_pool, key=lambda k: (-G.nodes[k]['length'], str(k)))
        logger.trace(
            f'Conflict in {each_gene} with {max_pool}, choose {repre_with_max_len}')
        return repre_with_max_len
    elif len(max_pool) == 0:
        return None


def classify_paralogs(members):
    class_dict = defaultdict(list)
    for member in sorted(members):
        strain_index, _ = member.split(':', 1)
        class_dict[strain_index].append(member)
    para_clusts = []
    other_clusts = []
    for clust in class_dict.values():
        if len(clust) > 1:
            para_clusts.extend(clust)
        else:
            other_clusts.extend(clust)
    return [para_clusts], other_clusts


def get_paralogs_repre(members):
    # Find a paralogous gene that has the most occurrences in the members
    counts = Counter(member.split(':')[0] for member in members)
    # Filter out and sort deterministically (break count ties by strain index)
    filtered_elements = sorted(
        ((strain_idx, cnt) for strain_idx, cnt in counts.items() if cnt >= 2),
        key=lambda x: (-x[1], int(x[0]) if x[0].isdigit() else 0, x[0]),
    )

    if not filtered_elements:
        return None

    best_strain, max_count = filtered_elements[0]
    paralog_repre = defaultdict(list)
    this_count = 0
    for each_gene in members:
        strain_index, _ = each_gene.split(':', 1)
        if strain_index == best_strain:
            paralog_repre[each_gene] = [each_gene]
            this_count += 1
        if this_count == max_count:
            return paralog_repre


def generate_network(pg: Pangenome, tree: Tree, guide_dict: dict = None, new_strain_indices: set = None):
    '''
    Put the index of the gene into the network,
    If the gene is a paralog, it will be split to the single node.
    Then merge nodes according to the synteny information

    pg: Pangenome object
    tree: nx.DiGraph from trimmed N-rooted fusion tree from iterative cd-hit results
    guide_dict: optional dict mapping gene_id -> previous cluster name (for add mode)
    new_strain_indices: optional set of strain indices for newly added genomes

    return:
        G: nx.Graph link all the nodes with its real relative distance in the genome
        tree: nx.DiGraph update the node if the node is a paralog
    '''

    G = nx.Graph()
    para_dict = defaultdict(list)

    member2node = {}
    orth_identity_tree: nx.DiGraph = tree.orth_identity_tree
    split_result_map = defaultdict(list)

    logger.info(
        f'---- Adding high confidence nodes as the network\'s backbone...')
    for node in tqdm(tree.leaf_root.keys(), unit=' node', desc=tqdm_.step(3), disable=pg.disable_tqdm):
        has_para = orth_identity_tree.nodes[node]['has_para']
        if has_para:
            para_dict[node] = sorted(orth_identity_tree.nodes[node]['members'])
            for each_gene in para_dict[node]:
                falen = pg.falen[each_gene]
                _strain = int(each_gene.split(':')[0])
                _has_new = bool(
                    new_strain_indices and _strain in new_strain_indices)
                G.add_node(each_gene, length=falen, members={each_gene},
                           strains={_strain}, has_para=False, has_new=_has_new,
                           repre_nodes=[each_gene])
                member2node[each_gene] = each_gene
        else:
            member2node.update(
                {_: node for _ in orth_identity_tree.nodes[node]['members']})
            falen = pg.falen[node]
            _strains = orth_identity_tree.nodes[node]['strains']
            _has_new = bool(
                new_strain_indices and _strains.intersection(new_strain_indices))
            G.add_node(node, length=falen, members=orth_identity_tree.nodes[node]['members'],
                       strains=_strains, has_para=False, has_new=_has_new, repre_nodes=[node])
            split_result_map[node].append(node)
    del pg.falen
    logger.info(f'---- Connecting adjacent nodes as the backbone edges...')
    for strain_index in tqdm(pg.strain_dict.keys(), unit=' edge', desc=tqdm_.step(3), disable=pg.disable_tqdm):
        gene_num = pg.strain_dict[strain_index].gene_num
        for contig_index, gene_count in enumerate(gene_num):
            prev_gene = f'{strain_index}:{contig_index}:0'
            if gene_count > 0:
                repre_prev_gene = member2node[prev_gene]
                for gene_index in range(1, gene_count):
                    curr_gene = f'{strain_index}:{contig_index}:{gene_index}'
                    repre_curr_gene = member2node[curr_gene]
                    G.add_edge(repre_prev_gene, repre_curr_gene)
                    repre_prev_gene = repre_curr_gene
    del member2node

    logger.info(
        f'---- Attempting to split potential paralogous genes based on synteny...')
    relabel_dict = {}

    for repre_node, clusts in tqdm(para_dict.items(), unit=' paralog', desc=tqdm_.step(3), disable=pg.disable_tqdm):

        # seperate paralogs and other clusters with signle strain
        para_clusts, other_clusts = classify_paralogs(clusts)
        para_context = {}
        for each_clust in clusts:
            para_context[each_clust] = tree.get_context(each_clust, flank=10)
        logger.debug(
            f'---- Splitting the paralogous clusts of {repre_node} with {len(clusts)} nodes...')
        while True:
            split_clusts = para_clusts
            para_clusts = []
            has_para = False
            for para_clust in split_clusts:
                # get the most strain representative
                para_repre = get_paralogs_repre(para_clust)
                if para_repre:
                    has_para = True
                else:
                    # until all paralogs are processed
                    para_clusts.append(para_clust)
                    continue
                for each_gene in para_clust:
                    if each_gene in para_repre:
                        continue
                    max_repre = select_repre_node(
                        G, tree, each_gene, para_repre, para_context, guide_dict=guide_dict)

                    if not max_repre:
                        logger.debug(
                            f'No repre for {each_gene}, set as itself')
                        para_repre[each_gene] = [each_gene]
                    else:
                        para_repre[max_repre].append(each_gene)
                para_clusts.extend(para_repre.values())
            if not has_para:  # after all paralogs are processed, try to assign the other clusters to the splitted paralogous clusters
                para_repre = defaultdict(list)
                para_repre_map = {}
                for each_clust in para_clusts:
                    repre = each_clust[0]
                    para_repre[repre] = each_clust
                    for each_gene in each_clust:
                        para_repre_map[each_gene] = repre

                for each_other_clust in other_clusts:
                    max_repre = select_repre_node(
                        G, tree, each_other_clust, para_repre_map.keys(), para_context, guide_dict=guide_dict)
                    if not max_repre:
                        logger.debug(
                            f'No repre for {each_other_clust}, set as itself')
                        para_repre[each_other_clust] = [each_other_clust]
                        para_repre_map[each_other_clust] = each_other_clust
                    else:
                        max_repre = para_repre_map[max_repre]
                        para_repre[max_repre].append(each_other_clust)
                para_clusts = para_repre.values()
                break
        logger.debug(
            f'{len(split_clusts)} paralogs split into {len(para_clusts)} clusters')
        for each_clust in para_clusts:
            if len(each_clust) > 1:
                target_node = min(
                    each_clust, key=lambda k: (-G.nodes[k]['length'], str(k)))
                G = merge_node(G, pg, None, sources=each_clust,
                               target=target_node)
            else:
                # node member (through clustering) that cannot be merged through synteny but they always have very high identity
                target_node = each_clust[0]
            relabel_dict.update({target_node: f'{repre_node}_{target_node}'})
            G.nodes[target_node]['repre_nodes'] = [
                f'{repre_node}_{target_node}']
            split_result_map[repre_node].append(f'{repre_node}_{target_node}')

    nx.relabel_nodes(G, relabel_dict, copy=False)
    tree.load_split_result_map(split_result_map)

    logger.info(f'---- Updating the paralogous nodes...')
    update_nodes = defaultdict(list)
    for node in G.nodes():
        if '_' in node:
            father, child = node.split('_')
            update_nodes[father].append(node)
    for father, childs in update_nodes.items():
        root = tree.leaf_root[father]
        del tree.leaf_root[father]
        for child in childs:
            tree.leaf_root[child] = root
            for member in G.nodes[child]['members']:
                tree.member_leaf[member] = child

    root_leaf = defaultdict(set)
    for node in tree.leaf_root:
        root_leaf[tree.leaf_root[node]].add(node)
    tree.root_leaf = root_leaf

    leaf_member = defaultdict(set)
    leaf_member_strains = defaultdict(set)
    for member in tree.member_leaf:
        leaf_member[tree.member_leaf[member]].add(member)
        leaf_member_strains[tree.member_leaf[member]].add(
            int(member.split(':')[0]))
    tree.leaf_member = leaf_member
    tree.leaf_member_strains = leaf_member_strains

    return G, tree


def get_pan_clust(G: nx.Graph, pg: Pangenome, tree: Tree, clust):

    clust_nodes = G.nodes[clust]
    nodes = defaultdict(set)
    repre_node = None
    repre_node_len = 0

    for node in sorted(clust_nodes['repre_nodes'], key=str):
        child_node = node.split('_')[1] if '_' in node else node
        members = tree.leaf_member[node]
        nodes[node].update(members)
        annot = pg.annot[child_node]
        if annot['len'] > repre_node_len:
            repre_node = child_node
            repre_node_len = annot['len']

    subgraph = tree.raw_distance_graph.subgraph(nodes.keys())

    # cache the count of each node
    counts = {node: len(members) for node, members in nodes.items()}

    edge_weights = []
    pair_counts = []
    for u, v, weight in subgraph.edges(data='weight'):
        if weight is None:
            continue
        edge_weights.append(weight)
        pair_counts.append(counts[u] * counts[v])

    if edge_weights:
        weights_arr = np.asarray(edge_weights, dtype=float)
        counts_arr = np.asarray(pair_counts, dtype=float)
        minimum_id = float(np.min(weights_arr))
        mean_val = float(np.average(weights_arr, weights=counts_arr))
        average_id = round(mean_val, 5)
        var = round(float(np.average((weights_arr - mean_val) ** 2, weights=counts_arr)), 5)
    else:
        minimum_id = 1
        average_id = 1
        var = 0

    node_set = set(nodes)

    uni = 0
    for u, v, weight in tree.raw_distance_graph.edges(node_set, data='weight'):
        if weight is not None and ((u in node_set) ^ (v in node_set)):
            if weight > uni:
                uni = weight

    my_pan_clust = Panclust(one_pan=clust_nodes['members'], min=minimum_id, repre_node=repre_node,
                            uni=uni, var=var, mean=average_id)
    return my_pan_clust


_MAX_BALL_CACHE_NODES = 2048


def _bounded_bfs_ball(G: nx.Graph, source, max_depth: int, max_nodes: int = _MAX_BALL_CACHE_NODES):
    """Return the set of vertices within ``max_depth`` edges of ``source``.

    Returns ``None`` if the neighborhood exceeds ``max_nodes`` so high-degree
    hubs cannot inflate ``pre_compute`` memory usage.
    """
    adj = G.adj
    visited = {source}
    frontier = [source]
    for _ in range(max_depth):
        if not frontier:
            break
        next_frontier = []
        for u in frontier:
            for w in adj[u]:
                if w not in visited:
                    visited.add(w)
                    if len(visited) > max_nodes:
                        return None
                    next_frontier.append(w)
        frontier = next_frontier
    return visited


def similarity_partition(tree: Tree, G: nx.Graph, nodes, search_distance, pre_compute, pre_changed_nodes):
    try:
        nodes = sorted(nodes)
    except TypeError:
        nodes = sorted(nodes, key=str)
    node_distances = {}
    # Invalidate cached d-hop balls touching any node changed in the prior round.
    # If B_d(u) is disjoint from pre_changed_nodes, B_d(u) is strictly unchanged.
    if pre_changed_nodes and pre_compute:
        for v in nodes:
            cached = pre_compute.get(v)
            if cached is not None and not cached.isdisjoint(pre_changed_nodes):
                del pre_compute[v]
    # G is undirected and immutable during this call. For large groups,
    # reuse neighbor sets for one- and two-hop hits, without populating
    # pre_compute (only failed searches populate per-node d-hop balls).
    neighbors = None
    if len(nodes) >= 32 and search_distance >= 2:
        neighbors = {v: set(G[v]) for v in nodes}
    uncacheable = set()
    for a, b in itertools.combinations(nodes, 2):
        # If both endpoints have cached d-hop balls and they are disjoint,
        # dist_G(a, b) > 2 * search_distance is guaranteed (O(N) cache total).
        ball_a = pre_compute.get(a)
        ball_b = pre_compute.get(b)
        if ball_a is not None and ball_b is not None and ball_a.isdisjoint(ball_b):
            continue
        if neighbors is not None:
            if b in neighbors[a]:
                if G.degree(a) > 1 or G.degree(b) > 1:
                    node_distances[(a, b)] = 2
                continue
            if not neighbors[a].isdisjoint(neighbors[b]):
                # A shared neighbor necessarily has degree >= 2. Distances
                # in this function count vertices, including both endpoints.
                node_distances[(a, b)] = 3
                continue
        _, path = shortest_path_length_with_max_length(
            G, a, b, {}, search_distance)
        if path:
            for each_node in path:
                if G.has_node(each_node) and G.degree(each_node) > 1:
                    node_distances[(a, b)] = len(path)
                    break
        else:
            if a not in pre_compute and a not in uncacheable:
                ball = _bounded_bfs_ball(G, a, search_distance)
                if ball is None:
                    uncacheable.add(a)
                else:
                    pre_compute[a] = ball
            if b not in pre_compute and b not in uncacheable:
                ball = _bounded_bfs_ball(G, b, search_distance)
                if ball is None:
                    uncacheable.add(b)
                else:
                    pre_compute[b] = ball
    del neighbors
    if not node_distances:
        return [], []
    # Component membership only requires connectivity. Avoid a second
    # collection of all pairs and a linear nodes.index() scan per endpoint.
    index = {node: i for i, node in enumerate(nodes)}
    row_ind = np.fromiter((index[a] for a, _ in node_distances), dtype=np.intp)
    col_ind = np.fromiter((index[b] for _, b in node_distances), dtype=np.intp)
    csr = csr_matrix((np.ones(len(row_ind), dtype=bool), (row_ind, col_ind)),
                     shape=(len(nodes), len(nodes)))
    _, labels = ccomps(csr, directed=False)
    del index, row_ind, col_ind, csr

    # A dictionary that maps each label to the nodes that belong to it
    components = defaultdict(list)
    for i, label in enumerate(labels):
        components[label].append(nodes[i])

    need_merge_nodes = []
    merge_node_attr = []  # store the similarity and distance of each node pair

    for leaf in components.values():
        if len(leaf) > 1:
            this_nodes = set()
            node_map = {}
            for node in leaf:
                for each_node in G.nodes[node]['repre_nodes']:
                    node_map[each_node] = node
                    this_nodes.add(each_node)
            subgraph = tree.distance_graph.subgraph(this_nodes)
            sub_comps = sorted(
                (sorted(sc, key=str) for sc in nx.connected_components(subgraph)),
                key=lambda sc: str(sc[0]) if sc else "",
            )
            for sub_components in sub_comps:
                result = set()
                for component in sub_components:
                    result.add(node_map[component])
                if len(result) > 1:
                    try:
                        cluster_nodes = sorted(result)
                    except TypeError:
                        cluster_nodes = sorted(result, key=str)
                    need_merge_nodes.append(cluster_nodes)
                    cluster_attr = {}

                    for node1, node2 in itertools.combinations(cluster_nodes, 2):
                        dist = node_distances.get(
                            (node1, node2), node_distances.get((node2, node1), None))
                        if not dist:
                            continue

                        repre_nodes1 = sorted(G.nodes[node1]['repre_nodes'], key=str)
                        repre_nodes2 = sorted(G.nodes[node2]['repre_nodes'], key=str)
                        max_similarity = 0
                        # Traverse all edges between node1 and node2's repre_nodes to find the maximum weight
                        for rn1, rn2 in itertools.product(repre_nodes1, repre_nodes2):
                            if subgraph.has_edge(rn1, rn2):
                                edge_weight = tree.distance_graph[rn1][rn2].get(
                                    'weight', 0)
                                max_similarity = max(
                                    max_similarity, edge_weight)
                                if max_similarity >= tree.dup_id:
                                    break
                        if not max_similarity:
                            continue
                        cluster_attr.update({(node1, node2): (
                            max_similarity, dist)})
                    merge_node_attr.append(cluster_attr)

    return need_merge_nodes, merge_node_attr


def merge_by_similarity(G: nx.Graph, pg: Pangenome, tree: Tree, fast: bool = False, sensitivity: str = 'strict', radius: int = 3, context_sim: float = 0, flank: int = 5, disable: bool = True, step: int = 4, guide_dict: dict = None, new_strain_indices: set = None):

    from pgap2.utils.arrangement_detector import _guide_says_merge
    use_guide = guide_dict is not None

    search_distance = radius*2+1
    root_leaf = tree.root_leaf

    iter_count = 0
    removed_nodes = tree.get_removed_nodes()

    merge_event = True
    pre_compute = {}
    changed_nodes = set()
    while merge_event:
        iter_count += 1
        merge_event = False
        pre_changed_nodes = changed_nodes
        changed_nodes = set()
        if pre_changed_nodes and pre_compute:
            stale_keys = [
                k for k, ball in pre_compute.items()
                if not ball.isdisjoint(pre_changed_nodes)
            ]
            for k in stale_keys:
                del pre_compute[k]
        for root_key in tqdm(sorted(root_leaf.keys()), unit=f" Round: {iter_count}", disable=disable, desc=tqdm_.step(step=step)):
            main_nodes = root_leaf[root_key]
            if len(main_nodes) == 1:
                continue
            exists_nodes = sorted(
                (node for node in main_nodes if node not in removed_nodes),
                key=str,
            )
            if len(exists_nodes) < 2:
                continue

            # --- Guide fast path: skip similarity_partition for all-old-gene groups ---
            if use_guide and all(not G.nodes[n].get('has_new', False) for n in exists_nodes):
                # Group nodes by their guide cluster
                cluster_groups = defaultdict(list)
                for n in exists_nodes:
                    for m in sorted(G.nodes[n]['members'], key=str):
                        c = guide_dict.get(m)
                        if c is not None:
                            cluster_groups[c].append(n)
                            break  # one member is enough to identify the cluster
                # Merge nodes that belong to the same previous cluster
                for cluster_id, group_nodes in cluster_groups.items():
                    # deduplicate, preserve order
                    unique_nodes = list(dict.fromkeys(group_nodes))
                    if len(unique_nodes) < 2:
                        continue
                    # Filter out already-removed nodes
                    alive = [
                        n for n in unique_nodes if n not in removed_nodes and G.has_node(n)]
                    if len(alive) < 2:
                        continue
                    target = min(alive, key=lambda x: (-G.nodes[x]['length'], str(x)))
                    G = merge_node(G, pg, tree, alive, target=target)
                    merge_event = True
                    for v in alive:
                        if v != target:
                            removed_nodes.add(v)
                            changed_nodes.update({target, v})
                logger.debug(
                    f'Guide-based merging completed for {len(cluster_groups)} clusters in this round.')
                continue

            logger.trace(
                f'Process {len(exists_nodes)} nodes in {main_nodes} with search distance {search_distance}...')
            if len(exists_nodes) >= 1000:
                size = len(exists_nodes)
                logger.info(f'Merge round {iter_count}: {size} nodes, '
                            f'{size * (size - 1) // 2} possible pairs')
            started = monotonic()
            need_merge_nodes, merge_node_attr = similarity_partition(
                tree, G, exists_nodes, search_distance, pre_compute, pre_changed_nodes)
            elapsed = monotonic() - started
            if elapsed >= 30:
                logger.info(f'Similarity partition: {len(exists_nodes)} nodes, '
                            f'{len(need_merge_nodes)} candidate groups in {elapsed:.1f}s')
            logger.trace(f'Found {len(need_merge_nodes)} merge candidates...')

            if not need_merge_nodes:
                continue

            for clusters, cor_attr in zip(need_merge_nodes, merge_node_attr):
                if fast:
                    longest_node = min(
                        clusters, key=lambda x: (-G.nodes[x]['length'], str(x)))
                    G = merge_node(G, pg, tree, clusters,
                                   target=longest_node)
                    merge_event = True
                    for v in clusters:
                        if v != longest_node:
                            changed_nodes.update(set([longest_node, v]))
                            removed_nodes.add(v)
                else:
                    split_clust_map = {_: _ for _ in clusters}
                    sorted_edges = sorted(
                        cor_attr.items(), key=lambda x: (-x[1][0], x[1][1], str(x[0][0]), str(x[0][1])))
                    logger.trace(
                        f'Process {len(sorted_edges)} nodes itertively')

                    changed_result = {}
                    for (u, v), (identity, distance) in sorted_edges:
                        u = find_final_node(u, split_clust_map)
                        v = find_final_node(v, split_clust_map)

                        if u == v:
                            continue
                        u_i = len(G.nodes[u]['repre_nodes'])
                        v_i = len(G.nodes[v]['repre_nodes'])
                        flag = False

                        # --- Guide-based shortcut for add mode ---
                        if use_guide:
                            guide_result = _guide_says_merge(
                                G, guide_dict, u, v)
                            if guide_result is not None:
                                need_merge = guide_result
                                flag = True

                        if (u, v) in changed_result and not flag:
                            pre_u_i, pre_v_i, pre_need_merge = changed_result[(
                                u, v)]
                            if u_i == pre_u_i and v_i == pre_v_i:
                                need_merge = pre_need_merge
                                flag = True

                        if not flag:
                            logger.trace(
                                f'[Fine analysis] Checking {u} and {v} with identity {identity}, context_sim {context_sim}, flank {flank}, sensitivity {sensitivity}')
                            # Check if the nodes need
                            need_merge = merge_judge(
                                tree, G, pg, u, v, identity, context_sim, flank, sensitivity)
                            changed_result[(u, v)] = (u_i, v_i, need_merge)
                            changed_result[(v, u)] = (v_i, u_i, need_merge)

                        if need_merge:
                            if (G.nodes[u]['length'] > G.nodes[v]['length']
                                    or (G.nodes[u]['length'] == G.nodes[v]['length'] and str(u) <= str(v))):
                                u, v = u, v
                            else:
                                u, v = v, u
                            G = merge_node(G, pg, tree, [u, v], target=u)
                            removed_nodes.add(v)
                            split_clust_map[v] = u
                            merge_event = True
                            changed_nodes.update(set([u, v]))
    if pg.retrieve:
        logger.info(f'---- Retrieving genes from the removed nodes...')
        tree.set_removed_nodes(removed_nodes)
    return (G, pg, tree)


def mcl(pg: Pangenome, tree: Tree):
    mcl_result = f'{pg.outdir}/mcl.result'
    fd, mcl_abc = tempfile.mkstemp(
        prefix='.pgap2_mcl_', suffix='.abc', dir=pg.outdir)
    os.close(fd)
    safe_mcl_result = shlex.quote(mcl_result)
    safe_mcl_abc = shlex.quote(mcl_abc)
    safe_alignment_result = shlex.quote(tree.alignment_result)
    try:
        run_command(
            f"{sfw.mcxdeblast} -m9 --score r --line-mode=abc {safe_alignment_result} > {safe_mcl_abc} 2>/dev/null")
        run_command(
            f"{sfw.mcl} {safe_mcl_abc} --abc -I 1.5 -te {pg.threads} -o {safe_mcl_result} >/dev/null 2>&1")
    finally:
        if os.path.exists(mcl_abc):
            os.remove(mcl_abc)

    G = nx.Graph()
    G.add_nodes_from(tree.raw_distance_graph.nodes(data=True))
    raw_G = tree.raw_distance_graph
    with open(mcl_result, 'r') as fh:
        for line in fh:
            line = line.rstrip()
            clust = line.split('\t')
            for a, b in itertools.combinations(clust, 2):
                if raw_G.has_edge(a, b):
                    G.add_edge(a, b, weight=raw_G[a][b]['weight'])
    tree.load_distance_graph(G)


def is_complete_graph(G):
    n = len(G.nodes())
    return nx.is_connected(G) and len(G.edges()) == n * (n - 1) / 2


def get_expect_identity(tree: Tree, G: Pangenome, pg: Pangenome):
    all_range_value = []
    for clusts in tree.root_leaf.values():
        strain_all = set()
        need_next = True
        for clust in clusts:
            if strain_all.intersection(tree.leaf_member_strains[clust]):
                need_next = False
                break
            strain_all.update(tree.leaf_member_strains[clust])
        if not need_next:
            continue
        if len(strain_all) >= pg.hconf_count_thre and len(clusts) > 1:
            subgraph = tree.distance_graph.subgraph(clusts)
            if not is_complete_graph(subgraph):
                continue
            weight_set = set()
            need_next = True
            for a, b in itertools.combinations(clusts, 2):
                _, path = shortest_path_length_with_max_length(
                    G, a, b, {})
                if not path:
                    need_next = False
                    break
                if tree.distance_graph.has_edge(a, b):
                    weight_set.add(tree.distance_graph[a][b]['weight'])
            if not need_next:
                continue
            range_value = max(weight_set) - min(weight_set)
            all_range_value.append(range_value)
    if not all_range_value:
        max_in_range = 1 - pg.para_id
        logger.warning(
            f"No valid range values found. returning default value of {max_in_range}")
    else:
        max_in_range = max(all_range_value)
    return round(max_in_range, 5)


def main(indir: str, outdir: str, evalue: float, hconf_thre: float, aligner: str, clust_method: str, falen: int, fast_mode: bool, threads: int, orth_id: float, para_id: float, dup_id: float, id_attr_key: str, type_filter: str, max_targets: int, coverage: float, LD: float, AS: float, AL: float, context_similarity: float, accurate: bool, exhaust_orth: bool, flank: int, disable: bool, annot: bool, gcode: int, retrieve: bool, radius: int, sensitivity: int, ins: bool):

    params = locals().copy()
    decode_status = False
    raw_file_dict = get_file_dict(indir)
    file_dict = filter_file_dict(raw_file_dict, annot=annot, warn=False)
    if os.path.exists(f'{outdir}/preprocess.pkl'):
        '''
        Found a previous preprocess.pkl file, loading...
        This file contains the parameters and file structure of the previous run.
        If the parameters are not match, it will raise a ValueError.
        If the file structure has changed, it will warn the user and reload the file structure from the current input directory.
        If the file structure is the same, it will load the pangenome and tree from the previous run.
        If the pangenome has invalid genes, it will warn the user and continue to the next step.
        '''
        logger.info(f'Found {outdir}/preprocess.pkl')
        logger.info(f'Loading...')
        with open(f'{outdir}/preprocess.pkl', 'rb') as fh:
            previous: PklCheck = pickle.load(fh)
            logger.info(f'Check the previous file parameters...')
            decode_status = previous.decode(
                orth_id=orth_id, para_id=para_id, dup_id=dup_id, accurate=accurate, coverage=coverage, id_attr_key=id_attr_key, type_filter=type_filter, LD=LD, AS=AS, AL=AL, evalue=evalue, aligner=aligner, clust_method=clust_method, falen=falen, annot=annot, retrieve=retrieve, gcode=gcode, max_targets=max_targets,)
            if decode_status:
                # success
                pg = previous.data_dump('pangenome')
                tree = previous.data_dump('tree')
                previous_file_dict = previous.data_dump('file_dict')

                # Consistency check: pg.strain_num must match file_dict
                if pg.strain_num != len(previous_file_dict):
                    logger.error(
                        f'Inconsistent preprocess.pkl: pangenome has {pg.strain_num} strains but file_dict has {len(previous_file_dict)} strains.')
                    logger.error(
                        f'This is likely caused by the preprocess step filtering out low-quality strains without --exclude_outlier flag in an older version.')
                    logger.error(
                        f'Please re-run the preprocess step (pgap2 prep) to regenerate a consistent preprocess.pkl.')
                    raise ValueError(
                        f'Inconsistent preprocess.pkl: strain count mismatch between pangenome ({pg.strain_num}) and file_dict ({len(previous_file_dict)})')

                if normalize_file_dict(previous_file_dict) != normalize_file_dict(file_dict):
                    logger.warning(
                        f'File structure has changed relative to cached {outdir}/preprocess.pkl')
                    total_name = list(previous_file_dict.keys(
                    )) + [k for k in file_dict.keys() if k not in previous_file_dict]

                    max_width = max(
                        [len(name) for name in total_name+['Previous', 'Current']])+2
                    logger.warning(
                        f'{"Previous":<{max_width}}\t{"Current":<{max_width}}')
                    logger.warning(f'{"-"*(max_width*2)}')
                    for strain in total_name:
                        cur_name = strain if strain in file_dict else ''
                        pre_name = strain if strain in previous_file_dict else ''
                        if cur_name != pre_name:  # added or removed strain
                            logger.warning(
                                f'{pre_name:<{max_width}}\t{cur_name:<{max_width}}')
                    logger.warning(f'{"-"*(max_width*2)}')
                    len_prev = len(previous_file_dict)
                    len_cur = len(file_dict)
                    logger.warning(
                        f'{len_prev:<{max_width}}\t{len_cur:<{max_width}}')
                    logger.warning(
                        f'Cached preprocess.pkl does not match current input {indir}; rebuilding from scratch.')
                    decode_status = False
                else:
                    if (previous.main_data.get('input_fingerprints') != fingerprint_file_dict(file_dict)
                            or previous.main_data.get('output_fingerprints') != project_output_fingerprints(outdir)):
                        logger.warning(
                            f'Input file contents or paired summary files changed relative to cached {outdir}/preprocess.pkl; rebuilding from scratch.')
                        decode_status = False
                    elif not rebind_cached_project(
                            pg, tree, outdir=outdir, aligner=aligner, threads=threads,
                            disable=disable, need_genome_index=retrieve, need_mpi=retrieve):
                        decode_status = False
                    else:
                        logger.info(
                            f'Load previous file structure from {outdir}/preprocess.pkl')

                if decode_status:
                    total_bad_gene_num = 0
                    for strain in tqdm(pg.strain_dict, unit=' strain', disable=disable, desc=tqdm_.step(1)):
                        bad_num = pg.strain_dict[strain].bad_gene_num
                        if bad_num > 0:
                            total_bad_gene_num += bad_num
                            logger.warning(
                                f'{strain} invalid gene count: {bad_num}')
                    if total_bad_gene_num > 0:
                        logger.info(
                            f'Total invalid gene count: {total_bad_gene_num}. Check it in log file: {outdir}/preprocess.log')

                    for _ in tqdm([dup_id, orth_id], unit=f" clust iteration", disable=disable, desc=tqdm_.step(2)):
                        ...
            else:
                logger.warning(
                    f'Previous file parameters is not match, start partition from the begining')

    if decode_status is False:
        '''
        Load strain from input directory
        If the previous preprocess.pkl file is not found or the parameters are not match,
        it will load the strain from the input directory and create a new pangenome object.
        '''
        stale_pkl = f'{outdir}/preprocess.pkl'
        if os.path.exists(stale_pkl):
            os.remove(stale_pkl)
        logger.info(f'Load strain from {indir}')
        pg = file_parser(
            indir=indir, outdir=outdir, annot=annot, threads=threads, disable=disable, retrieve=retrieve, falen=falen, gcode=gcode, id_attr_key=id_attr_key, type_filter=type_filter, prefix='partition')
        if pg.strain_num == 0:
            logger.error(
                f'No valid strain could be loaded from {indir}. Aborting partition to avoid reusing stale files in {outdir}.')
            raise ValueError(
                f'No valid strain loaded from {indir}.')
        file_prot = f'{outdir}/total.involved_prot.fa'
        logger.info(f'Total gene invovled in this project in: {file_prot}')
        pg.load_annot_file(f'{outdir}/total.involved_annot.tsv')
        pg.load_prot_file(file_prot)
        logger.info(
            f'Create distane tree with {pg.strain_num} strains')

        tree = generate_tree(
            input_file=file_prot, orth_list=[dup_id, orth_id], outdir=pg.outdir, evalue=evalue, aligner=aligner, falen=falen, disable=disable, threads=threads, max_targets=max_targets, coverage=coverage, ID=para_id, LD=LD, AS=AS, AL=AL, clust_method=clust_method)

        logger.info(
            f'To save the complete information of this project for breakpoint resume...')
        loaded_file_dict = OrderedDict(
            (s.strain_name, file_dict[s.strain_name])
            for _, s in sorted(pg.strain_dict.items())
            if s.strain_name in file_dict
        )
        pickle_preprocess = PklCheck(outdir=outdir, name='preprocess')
        pickle_preprocess.load('file_dict', main_data=loaded_file_dict)
        pickle_preprocess.load('input_fingerprints', main_data=fingerprint_file_dict(loaded_file_dict))
        pickle_preprocess.load('output_fingerprints', main_data=project_output_fingerprints(outdir))
        pickle_preprocess.load('pangenome', main_data=pg, parameter={'orth_id': orth_id, 'para_id': para_id, 'dup_id': dup_id, 'accurate': accurate,
                                                                     'id_attr_key': id_attr_key, 'type_filter': type_filter,
                                                                     'coverage': coverage, 'AS': AS, 'AL': AL, 'LD': LD, 'retrieve': retrieve,
                                                                     'evalue': evalue, 'aligner': aligner, 'clust_method': clust_method,
                                                                     'annot': annot, 'falen': falen, 'gcode': gcode, 'max_targets': max_targets})
        pickle_preprocess.load('tree', main_data=tree)
        pickle_preprocess.pickle_()

    '''
    load necessary parameters and file paths used to quick downstream analysis
    '''
    pg.orth_id = orth_id
    pg.para_id = para_id
    pg.dup_id = dup_id
    pg.accurate = accurate
    pg.exhaust_orth = exhaust_orth
    pg.retrieve = retrieve
    pg.evalue = evalue
    pg.aligner = aligner
    pg.LD = LD
    pg.AL = AL
    pg.AS = AS
    pg.load_hconf(hconf_thre=hconf_thre)

    # -----------------------------------partition step-----------------------------------#

    logger.info('Get the gene primal clust result by mcl')
    mcl(pg, tree)
    logger.info('Load the gene length information')
    pg.reload_nucl_file(tree)
    logger.info('Create synteny network')
    G, tree = generate_network(pg=pg, tree=tree)

    tree.load_para_id(para_id)
    tree.load_orth_id(orth_id)
    tree.load_dup_id(dup_id)
    logger.info('Build index')
    max_in_range = get_expect_identity(tree, G, pg)

    logger.info(f'Load expect identity: {max_in_range}')
    tree.load_expect_identity(max_in_range)
    logger.info(f'Clean up the distance graph according to paralogous genes')
    tree.update_distance_graph(disable=disable)
    logger.info(f'Merge by gene similarity')

    G, pg, tree = merge_by_similarity(G=G, pg=pg, tree=tree,
                                      sensitivity=sensitivity,
                                      radius=radius, fast=fast_mode,
                                      context_sim=context_similarity,
                                      flank=flank,
                                      disable=disable,)

    logger.info(f'Double check through gene synteny')
    G = merge_by_synteny(G, pg, tree,
                         context_sim=context_similarity,
                         flank=flank,
                         sensitivity=sensitivity,
                         ins=ins,
                         )

    logger.info(f'Reload the gene annotation')
    pg.reload_annot_file(retrieve=retrieve)

    if retrieve:
        logger.info(f'Retrieve gene from missing')
        G, pg, tree = retrieve_gene(G, pg, tree)
        G, pg, tree = merge_by_similarity(G=G, pg=pg, tree=tree,
                                          sensitivity=sensitivity,
                                          radius=radius, fast=fast_mode,
                                          context_sim=context_similarity,
                                          flank=flank,
                                          disable=disable, step=10)
        G = merge_by_synteny(G=G, pg=pg, tree=tree,
                             context_sim=context_similarity,
                             flank=flank,
                             sensitivity=sensitivity,
                             ins=ins, step=11
                             )

    logger.info('Organize the results')
    pg.init_pan_temp()

    bar = tqdm(range(G.number_of_nodes()), unit=f" Organize",
               disable=disable, desc=tqdm_.step(-1))
    for node in G.nodes():
        bar.update()
        my_pan_clust = get_pan_clust(G, pg, tree, node)
        pg.load_one_pan(pan_clust=my_pan_clust)
    bar.close()
    logger.info('Dump the gene content matrix')
    pg.dump_csv(outdir=outdir, prefix='pgap2.partition')
    logger.info('Dump the gene map graph')
    H = nx.Graph()
    H.add_nodes_from(G.nodes())
    H.add_edges_from(G.edges())
    nx.write_gml(H, f"{outdir}/pgap2.partition.map.gml")
    pickle_G = PklCheck(outdir=outdir, name='graph')
    pickle_G.load('graph', main_data=G)
    pickle_G.pickle_()

    logger.info(
        f'To save the basic results of this project for downstream visulization...')
    pickle_basic = PklCheck(outdir=outdir, name='basic')
    pickle_basic.load('basic', main_data=Basic(pg=pg, params=params))
    pickle_basic.pickle_()
    return 0
