# A short-window transfer to two or three moduli without CRT independence

Inspired by [the sharp 31–37–67 audit](https://github.com/eliottcassidy2000/math/blob/6e7dbf83352933e16d7dd2b66f6928078b22b29d/research/erdos-chan-pak-sharp-31-37-67-joint-avoidance-windows.md) and [the arbitrary-state short-window classification](https://github.com/eliottcassidy2000/math/blob/632f20651274753218b7f9dd6f44dd720bda8ba4/research/erdos-tribonacci-three-clock-sharp-local-avoidance.md). A different way to avoid independence assumptions is to forget synchronization entirely and prove that even independently chosen primitive starts cannot cover the time interval.

For the [three named skew return clocks](https://github.com/eliottcassidy2000/math/blob/687f6c54826b4c6e42a1b2b177b88398028f235e/research/chan-pak-actual-skew-clocks-four-step-nonvanishing.md), screen a modulus p^k by requiring that **no nonzero labeled triple determinant** in the bank below vanish mod p^k. Then:

* For **two** screened moduli, every **six** consecutive times contain one time with all six reads nonzero.
* For **three** screened moduli, every **nine** consecutive times contain one time with all nine reads nonzero.

These statements hold for separate arbitrary primitive starts at the different moduli. Neither coprime periods nor a maximal projective period is required. Any prime power exceeding 9,077,637,475,695,456 passes both screens. More usefully, the square already passes both screens at p in {23,31,37,67}; at p=5, the fourth power suffices. For specific clocks or primes the bounds can be improved, as the cited CRT audit demonstrates.

## Why the bank works

Use the seed rows and companion map in the linked named-clock proof. A bad position is assigned one of the three labels whose value vanishes. If three different positions are bad for the same modulus, select the corresponding three rows in a matrix M. The state is primitive, and the adjugate identity forces det(M)=0 modulo p^k. The screen makes this an **integer** zero determinant.

In the six- and nine-position banks, the only zero determinants for three distinct times use the same label three times and a translated pattern {0,3,4}. This is an exhaustive integer computation of 540 and 2,268 determinants, respectively. Thus any modulus covers at most three positions in these banks: a four-set would contain more than one distinct triple on a common minimum, which translated {0,3,4} triples cannot do.

To cover six positions with two moduli, each must contribute a disjoint triple. The only two translated exceptional triples fitting inside a six-window meet at position 4 (zero-based). To cover nine with three moduli would require three disjoint triples. Their starts lie in 0,...,4; two triples intersect if the start difference is 1, 3, or 4, leaving only distance 2. Three distinct starts cannot all have distance 2. This gives the bounds without coupling the phase variables at all.

## Replay

```python
from itertools import product, combinations
V=((81281,95481,190337),(82467,97335,193995),(83673,99225,197721))
R=[V]
for _ in range(8):
    R.append(tuple((b,c,a+b+c) for a,b,c in R[-1]))
def det(A,B,C):
    a,b,c=A; d,e,f=B; g,h,i=C
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
for L,cap in [(6,1512939579282576),(9,9077637475695456)]:
    values=[]
    for (i,j,k),(a,b,c) in product(combinations(range(L),3),
                                  product(range(3),repeat=3)):
        d=det(R[i][a],R[j][b],R[k][c])
        assert (d==0)==(a==b==c and j==i+3 and k==i+4)
        if d: values.append(abs(d))
    assert max(values)==cap
    for q in (23**2,31**2,37**2,67**2,5**4):
        assert all(d%q for d in values)
```

The width bounds concern this finite set of modulus constraints. They do not imply that the three counts are prime or that a given odd count occurs. The transferable part for difference-row problems is the strong named condition required to force every bad triple to fit a common stencil.
