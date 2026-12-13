"""Regression checks for streaming graph construction and bounded path search."""
from types import SimpleNamespace

import networkx as nx
import pytest

from pgap2.utils import generate_tree, partition
from pgap2.utils.graph_utils import shortest_path_length_with_max_length


def hit(a, b, identity, length=100):
    return f'{a}\t{b}\t{identity}\t{length}\t0\t0\t1\t100\t1\t100\t0\t100\t100\t100\n'


@pytest.mark.parametrize('batch_bytes', [1, 128, 4096])
def test_stream_preserves_order_and_last_weight(tmp_path, batch_bytes):
    source, output = tmp_path / 'hits', tmp_path / 'filtered'
    lines = [hit('a', 'a', 100), hit('a', 'b', 99), hit('c', 'd', 30),
             hit('b', 'a', 87.56), hit('b', 'c', 99, 10), hit('a', 'd', 70)]
    source.write_text(''.join(lines))
    g = nx.Graph()
    g.add_nodes_from(['a', 'isolated'])
    generate_tree._stream_alignment(source, output, g, ID=.7, LD=.6, AL=.6,
                                    AS=.6, batch_bytes=batch_bytes)
    assert output.read_text() == ''.join(lines[i] for i in (0, 1, 3, 5))
    assert list(g) == ['a', 'isolated', 'b', 'd']
    assert list(g.edges(data='weight')) == [('a', 'b', .876), ('a', 'd', .7)]


def test_empty_alignment(tmp_path):
    source, output = tmp_path / 'hits', tmp_path / 'filtered'
    source.touch()
    g = nx.empty_graph(2)
    generate_tree._stream_alignment(source, output, g, ID=.7, LD=.6, AL=.6, AS=.6)
    assert not output.read_bytes()
    assert list(g) == [0, 1] and not g.edges


@pytest.mark.parametrize('name', ['diamond.tsv', 'blast.tsv'])
def test_incremental_keeps_new_hits_before_previous(tmp_path, name):
    previous = tmp_path / 'previous'
    previous.mkdir()
    old, new = previous / name, tmp_path / name
    old.write_text(hit('a', 'b', 81))
    new.write_text(hit('x', 'b', 92))
    generate_tree._append_previous_alignment(new, previous)
    assert new.read_text() == hit('x', 'b', 92) + hit('a', 'b', 81)
    assert old.read_text() == hit('a', 'b', 81)
    with pytest.raises(ValueError):
        generate_tree._append_previous_alignment(old, previous)


def test_depth_is_per_frontier():
    g = nx.Graph([(0, 1), (0, 2), (1, 3), (3, 4)])
    assert shortest_path_length_with_max_length(g, 0, 4, {}, 2)[1] == [0, 1, 3, 4]
    assert shortest_path_length_with_max_length(g, 0, 4, {}, 1)[1] == []


def test_two_hop_and_cache_invalidation():
    g = nx.star_graph(32)
    g.add_edge(33, 34)  # isolated pair, neither endpoint has degree > 1
    for node in g:
        g.nodes[node]['repre_nodes'] = [node]
    d = nx.Graph()
    d.add_weighted_edges_from([(0, 1, .95), (1, 2, .9), (33, 34, .98)])
    tree = SimpleNamespace(distance_graph=d, dup_id=.99)
    cache = {1: {0}, 2: {0}}
    groups, attrs = partition.similarity_partition(tree, g, list(g), 7, cache, {0})
    assert len(groups) == 1 and set(groups[0]) == {0, 1, 2}
    assert {frozenset(k): v for k, v in attrs[0].items()} == {
        frozenset((0, 1)): (.95, 2), frozenset((1, 2)): (.9, 3)}
