# The exact smallest attaining bank on thirteen names has 12,064 tests

**Proved.** At 13 sites, the maximum relative distance in the fixed two-hidden-pair OR-cut problem is 189/754 by the [rational saddle certificate](https://github.com/eliottcassidy2000/math/blob/1c2c8c6d1c883481555b66c1c14cd6145368a95e/research/erdos-two-hidden-pair-banks-size-11-through-40.md). The symmetric integral bank has length 132,704, but the actual minimum attaining length is **12,064**, at distance **3,024**. The gap is a factor of eleven. Two cyclic Steiner triple systems, taken twice each, give the shorter bank.

## Lower bound: integrality sees a missing factor four

The forced size-three mass is 21/232; the binding distance is 189/754. Therefore an integer attaining length is m=3016t with t a positive integer, since lcm(232,754)=3016. On sizes 3,4,6 the symmetric reference of that length has respective per-cut counts (42,56,47)t/44. By the [exact face description](https://github.com/eliottcassidy2000/math/blob/5e43dadc0d6948c4ac3cbfe83df1790c316fa04c/research/erdos-two-pair-bank-rigidity-transition-at-thirteen.md), its perturbation on an allowed cut S is (-1)^|S| (M²−9) times f(S), for M=13−2|S| and some harmonic cubic f. In more detail, these expressions have Fourier weights at least eight (multiply a Walsh polynomial of degree at most five by full parity), are complement-invariant, and vanish off the allowed sizes and their complements. Their restriction to triples is injective, and the dimension of that family is the full 208 dimensions. Thus every perturbation has this form.

For a triple T write A_T for its actual integer count. The variation there is −40f(T); on sizes four and six it is respectively 16f(S) and −8f(S). As f(S)=Σ_{T⊂S}f(T) the actual counts on a four-set Q and a six-set S are consequently

```
B_Q = (14t − 2 Σ_{T⊂Q} A_T)/5,
C_S = (Σ_{T⊂S} A_T)/5 − 11t/4.
```

In particular integrality of even one C_S forces 4|t. This already gives the claimed lower bound.

## Attainment: two cyclic triple systems

Set t=4. Use two copies of each of the Steiner triple systems obtained by translating, modulo 13, the respective starter pairs

```
(0,1,4), (0,2,7)
(0,2,8), (0,9,12).
```

Each starter pair partitions the six nonzero unoriented differences, so each unordered pair lies in one triple of each system. Write X_T for the multiplicity of T in this four-system multiset and X(S) for its total inside S. Take the counts:

```
A_T = 2+5X_T,
B_Q = 8−2X(Q),
C_S = X(S)−3.
```

The pair contractions of A_T minus 42/11 vanish: a pair lies in eleven triples, with total X count four, so its A sum is 42. This is exactly the condition that the perturbation be harmonic. A four-set contains at most one triple from each individual Steiner system, so B is nonnegative. The finite check below verifies that every six-set has X(S)≥4, hence C is nonnegative. All comparisons involving at most seven names are invariant: the perturbation has no Fourier coefficients through weight six, and comparison indicators are complement invariant. This leaves only comparisons of completely disjoint matchings. On a prescribed eight-name support the only Fourier term which can change has that entire support as its label. Its coefficient is always −1/8: write the distance as a+b−2ab for the two binary OR answers a,b, each with top coefficient −1/4. Thus one canonical comparison for each eight-set suffices. Its distance is always at least 4,480, greater than 3,024. All binding types still attain 3,024.

The ingredients are the companion thread's harmonic trades and the cyclic difference-family mechanism, rather than a rounding of the symmetric bank. This is a finite query-bank theorem and does not claim a Gilbreath or Collatz proof.

## Plain integer replay

```python
from itertools import combinations
from collections import Counter

V=range(13)
def mask(L): return sum(1<<i for i in L)
T = Counter()
for a in [(0,1,4),(0,2,7),(0,2,8),(0,9,12)]:
    for j in V:
        T[mask((i+j)%13 for i in a)] += 2
assert all(sum(w for t,w in T.items() if t&q==q)==4
           for q in map(mask,combinations(V,2)))
def X(s): return sum(w for t,w in T.items() if t&s==t)
W = {}
for k in (3,4,6):
    for s in map(mask,combinations(V,k)):
        x=X(s)
        W[s]={3:2+5*x,4:8-2*x,6:x-3}[k]
assert min(W.values())>=0 and sum(W.values())==12064
assert min(X(s) for s in map(mask,combinations(V,6)))==4
def answer(edges,s):
    return any((e&s).bit_count()==1 for e in edges)
def distance(L,R):
    return sum(w for s,w in W.items() if answer(L,s)!=answer(R,s))
def paired(L):
    return [mask(L[:2]),mask(L[2:])]
assert min(distance(paired(U[:4]),paired(U[4:]))
           for U in combinations(V,8))==4480
assert all(distance([mask(e) for e in L],[mask(e) for e in R])==3024
           for L,R in [(((0,1),(2,3)),((0,2),(1,3))),
                       (((0,1),(2,3)),((0,1),(2,4))),
                       (((0,1),(2,3)),((0,1),(4,5)))])
```
