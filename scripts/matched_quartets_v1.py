"""Identify the four incident modeled groups on a unique internal gene edge."""
from functools import lru_cache
from seagate_project import require


def quartets(tree, tips, targets):
    masks = {}
    full = sum(tips.values())
    require(full.bit_count()==len(tips),"Duplicated taxon")
    for node in tree.traverse_postorder():
        masks[node] = tips.get(node.label,0) if node.is_leaf() else sum(masks[c] for c in node.children)
    require(masks[tree.root]==full,"Missing modeled tips")

    def adjacent(node,exclude):
        for c in node.children:
            if c is not exclude and masks[c]:
                yield c,c.edge_length
        if node.parent is not None and node.parent is not exclude and masks[node]!=full:
            yield node.parent,node.edge_length

    @lru_cache(None)
    def near(node,prev):
        if node.is_leaf():
            return 0.,node.label
        options = []
        for c,length in adjacent(node,prev):
            d,label = near(c,node)
            options.append((d+length,label))
        return min(options)

    mapped = {}
    for node,mask in masks.items():
        if node.parent is None or min(mask.bit_count(),(full^mask).bit_count())<2:
            continue
        key = min(mask,full^mask)
        mapped[key] = None if key in mapped else node
    for side in targets:
        part = full & side
        node = mapped[min(part,full^part)]
        require(node is not None and node.edge_length>0, (hex(side),"Ambiguous gene edge"))
        groups = []
        for u,v in ((node,node.parent),(node.parent,node)):
            opts = [near(c,u)[1] for c,_ in adjacent(u,v)]
            groups.append(sorted(opts))
        if masks[node]!=part:
            groups.reverse()
        if list(map(len,groups))!=[2,2]:
            yield side,[],node
            continue
        quartet = groups[0]+groups[1]
        require(len(set(quartet))==4 and [bool(tips[t]&side) for t in quartet]==[True,True,False,False],
                "Quartet orientation")
        yield side,quartet,node
    near.cache_clear()
