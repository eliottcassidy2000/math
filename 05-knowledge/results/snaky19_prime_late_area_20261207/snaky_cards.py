"""Complete backward classification on the infinite square board at Maker horizon seven."""
from collections import Counter
from functools import cache


TARGET = frozenset([(0, 0), (1, 0), (2, 0), (3, 0), (3, 1), (4, 1)])


def orientations(cells):
    for swap in (False, True):
        for sx in (-1, 1):
            for sy in (-1, 1):
                yield frozenset((sx*(y if swap else x), sy*(x if swap else y))
                                for x, y in cells)


def canonical(cells):
    def translate(shape):
        x0 = min(x for x,y in shape)
        y0 = min(y for x,y in shape)
        return tuple(sorted((x-x0, y-y0) for x,y in shape))
    return min(translate(shape) for shape in orientations(cells))


def placements_meeting(cells):
    return {frozenset((x+a-i,y+b-j) for a,b in shape)
            for shape in orientations(TARGET) for i,j in shape for x,y in cells}


def fork_types():
    types = set()
    for other in placements_meeting(TARGET) - {TARGET}:
        common = TARGET & other
        assert len(common) <= 4
        if len(common) == 4:
            for x in TARGET - other:
                for y in other - TARGET:
                    types.add(canonical(common | {x,y}))
    return types


@cache
def residuals(five):
    return frozenset(target-five for target in placements_meeting(five)
                     if len(target-five) <= 2)


def wins_from_five(five, blocked):
    live = [edge for edge in residuals(five) if not edge & blocked]
    singletons = {next(iter(edge)) for edge in live if len(edge) == 1}
    pairs = [edge for edge in live if len(edge) == 2]
    for reply in list(frozenset().union(*live)) + [None]:
        if singletons - {reply}:
            continue
        degree = Counter(x for pair in pairs if reply not in pair for x in pair)
        if max(degree.values(), default=0) < 2:
            return False
    return True


def extensions(parent, types):
    x,y = next(iter(parent))
    result = set()
    for template in types:
        for shape in orientations(template):
            for a,b in shape:
                placed = frozenset((i+x-a,j+y-b) for i,j in shape)
                if parent < placed:
                    result.add(placed)
    return result


def classify():
    families = {6: fork_types()}
    assert len(families[6]) == 19

    @cache
    def children(parent):
        return extensions(parent, families[len(parent)+1])

    @cache
    def future(parent):
        if len(parent) == 5:
            return frozenset().union(*residuals(parent))
        return frozenset().union(*(child-parent | future(child) for child in children(parent)))

    @cache
    def wins(parent, blocked):
        if len(parent) == 5:
            return wins_from_five(parent, blocked)
        viable = [child for child in children(parent) if not child & blocked]
        for reply in list(future(parent)-blocked) + [None]:
            after = blocked if reply is None else blocked | {reply}
            if not any(not after & child and wins(child, after & future(child))
                       for child in viable):
                return False
        return True

    sizes = []
    for k in (5, 4, 3):
        candidates = {canonical(set(template)-{x})
                      for template in families[k+1] for x in template}
        families[k] = {p for p in candidates if wins(frozenset(p), frozenset())}
        sizes.append((len(candidates), len(families[k])))
        print(k, "stones:", len(candidates), "candidates,", len(families[k]), "winning types")
        for p in sorted(families[k]):
            print(" ", p)
    assert sizes == [(56,6), (18,2), (4,0)]
    assert {canonical(TARGET-{x}) for x in TARGET} <= {
        canonical(set(template)-{x}) for template in families[6] for x in template}


if __name__ == "__main__":
    classify()
