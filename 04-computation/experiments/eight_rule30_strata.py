"""Combine exact first-difference sums with the Rule 90 address weights."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from sys import argv

from eight_rule30_mergers import check, masks, root, valuation


def main(grid):
    k = 11
    n = 1 << k
    check(len(grid) == k+1 and all(len(row) == k+1 for row in grid))
    check(sum(map(sum,grid)) == 17172272960)
    pairs = [n*(n >> (j+1)) for j in range(k)]+[n]
    J = [(i,j) for i in range(k+1) for j in range(k+1)]
    means = {(i,j): F(grid[i][j],pairs[i]*pairs[j]) for i,j in J}
    check(all(abs(t)<=1 for t in means.values()))
    check(all(means[i,k]==means[k,i]==1 for i in range(k+1)))
    count = Counter(valuation(x^y) for x,y in product(root,repeat=2) if x!=y)
    weight = [F(count[i],56) for i in range(k)]+[F(0)]
    check(sum(weight)==1)
    full = [F(7,8)*w for w in weight]
    full[k]=F(1,8)
    # Verify the direct count at every XOR displacement.
    actual = masks(k,range(1,n,2))
    total = sum(actual.values())
    for x in range(n):
        i = valuation(x) if x else k
        check(F(actual[x],total)==full[i]*n/pairs[i])
    unif = [F(p,n*n) for p in pairs]
    def test(left,right):
        return sum(left[i]*right[j]*means[i,j] for i,j in J)
    check(test(full,unif)==F(1103268051707,8796093022208))
    check(test(unif,unif)==F(17172272960,1<<44))
    z = test(weight,weight)
    check(test(full,full)==F(15,64)+F(49,64)*z)
    off=F(sum(grid[i][j] for i,j in J if max(i,j)<k), (n*(n-1))**2)
    check(z==F(-11772521,26938034880512))
    check(test(full,full)==F(8246325435799,35184372088832))
    print('valuation counts',sorted(count.items()))
    print('nondegenerate sign, odd probability',z,float(z),(1-z)/2,float((1-z)/2))
    print('with diagonals',test(full,full))
    print('all nondegenerate pairs, uniform',off,float(off))
    # P_ij averages the purity inside the submatrices at each bit prefix.
    p={(i,j):F(sum(grid[u][v] for u,v in J if u>=i and v>=j),
               sum(pairs[i:])*sum(pairs[j:])) for i,j in J}
    for i,j in J:
        if i<k:
            check(p[i,j]<=p[i+1,j]<=2*p[i,j])
        if j<k:
            check(p[i,j]<=p[i,j+1]<=2*p[i,j])
        if max(i,j)<k:
            check(means[i,j]==4*p[i,j]-2*p[i+1,j]-2*p[i,j+1]+p[i+1,j+1])
            check(4*p[i,j]<=means[i,j]+3*p[i+1,j+1])
    for levels in [list(range(k)),[0,1,2,4,8],[0,3,6,9]]:
        bound=F(1)
        for i in reversed(levels):
            bound=(3*bound+means[i,i])/4
        print('chain',levels,bound,float(1/bound))
        check(bound>=p[0,0])
        if len(levels)==k:
            check(bound==F(46430690389,1099511627776))
    print('mean modulus bound by height')
    for h in range(1,k+1):
        v=max(abs(means[i,j]) for i in range(h) for j in range(h))
        print(h,v,float(v))


if __name__=='__main__':
    main([list(map(int,line.split())) for line in Path(argv[1]).read_text().splitlines()])
