"""Minimum parents for physical unit flips at six, with and without class labels."""
from collections import defaultdict
from itertools import combinations
from seeds import arc, class_ids, code, height, minimum, rows


def main():
    fives, sixes = rows(5), rows(6)
    five_ids, six_ids = class_ids(fives, 5), class_ids(sixes, 6)
    vertices = tuple(range(6))
    targets = {label: defaultdict(set) for label in ('marked', 'classes', 'heights')}
    for parent, r in enumerate(sixes):
        deleted = [five_ids[code(arc(r), [u for u in vertices if u!=v])] for v in vertices]
        for i, j in combinations(vertices, 2):
            changed = list(r)
            changed[i] ^= 1 << j
            changed[j] ^= 1 << i
            s = tuple(changed)
            a,b = height(r),height(s)
            if abs(a-b)!=2:
                continue
            other = six_ids[code(arc(s), vertices)]
            keys = ((parent,i,j), tuple(sorted((parent,other))), tuple(sorted((a,b))))
            for table,key in zip(targets.values(),keys):
                table[key].update((deleted[i],deleted[j]))
    for label, table in targets.items():
        supports = [{k for k,allowed in table.items() if i in allowed} for i in range(12)]
        best = minimum(supports,range(12),set(table))
        print(label,len(table),'targets',len(best[0]),'seeds',best)


if __name__=='__main__':
    main()
