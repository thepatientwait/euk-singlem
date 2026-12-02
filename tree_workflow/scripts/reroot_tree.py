#!/usr/bin/env python3
"""Reroot the FastTree tree: on the outgroup's MRCA edge if outgroup accessions are given and
found, else at the midpoint. Needs dendropy, so it runs as a script: rule in the taxonomy env
(a run: block would execute in the driver's Python, where dendropy is not installed)."""
try:
    from log_redirect import redirect_to_snakemake_log
except ImportError:
    redirect_to_snakemake_log = None


def farthest_leaf(start):
    """(leaf, distance) farthest from node ``start``, walking the tree as an undirected graph."""
    best, best_dist = start, 0.0
    stack, seen = [(start, 0.0)], {start}
    while stack:
        node, dist = stack.pop()
        if node.is_leaf() and dist > best_dist:
            best, best_dist = node, dist
        neighbours = [(child, child.edge.length or 0.0) for child in node.child_node_iter()]
        if node.parent_node is not None:
            neighbours.append((node.parent_node, node.edge.length or 0.0))
        for other, length in neighbours:
            if other not in seen:
                seen.add(other)
                stack.append((other, dist + length))
    return best, best_dist


def reroot_at_midpoint(tree):
    """Root at the midpoint of the longest tip-to-tip path. Linear time: dendropy's own
    reroot_at_midpoint compares all tip pairs, which ran past 2 h / 7 GB on 13,038 tips."""
    tip_a, _      = farthest_leaf(tree.leaf_nodes()[0])
    tip_b, length = farthest_leaf(tip_a)
    # walk up from both tips to their MRCA; the midpoint lies on one of these two paths
    mrca = tree.mrca(taxa=[tip_a.taxon, tip_b.taxon])
    for tip in (tip_a, tip_b):
        node, dist = tip, 0.0
        while node is not mrca:
            edge_length = node.edge.length or 0.0
            if dist + edge_length >= length / 2:
                below = length / 2 - dist
                tree.reroot_at_edge(node.edge, length1=edge_length - below, length2=below,
                                    update_bipartitions=False)
                return
            dist += edge_length
            node = node.parent_node


def reroot(path, outgroup=()):
    import dendropy
    tree = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    labels = set(tree.taxon_namespace.labels())
    valid = [acc for acc in outgroup if acc in labels]
    how = "midpoint"
    if len(valid) > 1:
        mrca = tree.mrca(taxon_labels=valid)
        if mrca is not None and mrca.edge is not None:
            length = mrca.edge.length
            half = 0.5 * length if length is not None else None
            tree.reroot_at_edge(mrca.edge, length1=half, length2=half, update_bipartitions=False)
            how = f"outgroup MRCA ({len(valid)} taxa)"
    if how == "midpoint":
        reroot_at_midpoint(tree)
    return tree, how


def main():
    if redirect_to_snakemake_log:
        redirect_to_snakemake_log()
    tree, how = reroot(str(snakemake.input.tree), list(snakemake.params.outgroup))
    tree.write(path=str(snakemake.output.rerooted_tree), schema="newick", unquoted_underscores=True)
    print(f"reroot_tree: rooted at {how}; {len(tree.leaf_nodes())} tips")


if __name__ == "__main__":
    main()
