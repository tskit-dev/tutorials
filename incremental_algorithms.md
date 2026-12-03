---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.12
    jupytext_version: 1.9.1
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

```{currentmodule} tskit
```

(sec_incremental)=
# Incremental algorithms

Much of the [efficiency](sec_what_is_analysis)
of the tskit approach comes from the use of incremental algorithms.
By considering only the difference between adjacent trees,
incremental algorithms avoid having to perform the same
calculation multiple times on different trees.

## Counting descendants with edge differences

The {meth}`TreeSequence.edge_diffs` iterator gives us the interval for the
next tree, the edges to remove and the edges to insert. Here we use those
updates to keep the number of nodes in each subtree, including its root.

```{code-cell} ipython3
import numpy as np
import tskit

tables = tskit.TableCollection(sequence_length=2)
for _ in range(4):
    tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0)
for time in [1, 1, 2]:
    tables.nodes.add_row(time=time)

# Sample 3 is always isolated. In the second interval, the other samples
# also split across two roots.
for parent, child in [(4, 0), (4, 1), (5, 2), (6, 4), (6, 5)]:
    tables.edges.add_row(0, 1, parent, child)
for parent, child in [(5, 0), (4, 1), (5, 2)]:
    tables.edges.add_row(1, 2, parent, child)
tables.sort()
ts = tables.tree_sequence()
```

Before the first tree, every node has a subtree of size one and no parent.
After that, `parents` carries each tree's parent links into the next update.
Subtractions follow those links as we remove edges. The next tree's
`parent_array` already reflects both the removals and the insertions.

At each breakpoint, remove all outgoing edges before adding incoming edges.
Outgoing edges arrive in decreasing parent time, and incoming edges arrive
in increasing parent time. The iterator groups each parent's edges together.
Removing edges from the top down detaches a child's full subtree before
removing edges inside it. We subtract its size from the parent and any
ancestors still connected to that parent. Inserting edges from the bottom
up builds a child's subtree before passing its count to its new parent
and any connected ancestors.

```{code-cell} ipython3
def update_ancestors(counts, parents, node, change):
    while node != tskit.NULL:
        counts[node] += change
        node = parents[node]


def subtree_sizes(ts):
    parents = np.full(ts.num_nodes, tskit.NULL, dtype=np.int32)
    counts = np.ones(ts.num_nodes, dtype=np.int64)
    for interval, edges_out, edges_in in ts.edge_diffs():
        for edge in edges_out:
            update_ancestors(counts, parents, edge.parent, -counts[edge.child])
            parents[edge.child] = tskit.NULL
        for edge in edges_in:
            parents[edge.child] = edge.parent
            update_ancestors(counts, parents, edge.parent, counts[edge.child])
        yield interval, parents, counts
```

We can check each count by traversing the matching tree directly. The final
entry of `tree.parent_array` belongs to the virtual root, so we omit it
when comparing parent IDs. The incremental iterator reuses its arrays.
Copy an array if you need to keep it after advancing to the next tree.
On `[1, 2)`, node `6` has no incident edges and its count has returned to
one. The traversal skips node `6` and visits isolated sample `3` as a root.

```{code-cell} ipython3
for tree, (interval, parents, counts) in zip(ts.trees(), subtree_sizes(ts), strict=True):
    assert tree.interval == interval
    np.testing.assert_array_equal(parents, tree.parent_array[:-1])
    for node in tree.nodes():
        assert counts[node] == sum(1 for _ in tree.nodes(root=node))
    print(interval, {root: counts[root] for root in tree.roots})
```
