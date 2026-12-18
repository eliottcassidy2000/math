# The prime-3 inverse-fold wheel at arbitrary depth

Extends [Euclid's Fibonacci and cubic counts](https://github.com/eliottcassidy2000/abstract-structures/blob/410c54e60e1a5866ee9809c42047941d050d07f1/abstract-concepts/gilbreath-inverse-fold-prime-three-fibonacci-and-cubic-growth.md). With a prescribed deepest row whose entries are all positive and nonzero modulo 3, the inverse sign-count transfer at depth r uses just **3·2^(r−1)** states. At three folds the exact growth base is **5.317412…**, not eight.

Fix the omitted prime-site residue 0, and track the current scaled site r_0∈{1,2} together with the current raw gap g. Up to simultaneous negation modulo 3 this has the three states a=(g=0), b=(g=r_0), c=(g=−r_0). Use Euclid's row matrices A for adding a nonzero folded residue with either sign, and 2B for adding a positive multiple of 3 with either sign (two integer labels, same residue destination):
```
A = [0 0 1; 1 0 0; 1 0 1],
B = [1 0 0; 0 0 1; 0 0 0].
```

For each of the r−1 intermediate rows keep the bit saying whether its current entry is nonzero modulo 3. To update, start from the prescribed deepest nonzero residue and go down to the raw row. If a row's old bit is u and the incoming newly updated bit from above is v, then the new bit and count of signs are:
```
v=0: (u, 2)
v=1, u=0: (1,2)
v=1, u=1: (0,1) and (1,1).
```
Finish with A or 2B based on the bit arriving at the raw row. These rules are independent of which nonzero residue was hidden by a bit; over F₃ the two signs either hit zero and a nonzero value once each, or both hit nonzero values if the old entry is zero. This makes the quotient exact for counts, not for reconstructing the signed lift. If an intermediate *integer* entry is zero, its two signs represent the same choice; the transfer overcounts, which is sound for an upper bound. Conversely at any fixed horizon one can choose each left seed positive and successively larger than the maximum total possible drift supplied by the row above it, all divisible by 3. Then every actual height stays positive, every counted sign is a different choice, and all upper-state paths from the all-zero intermediate bits and a are attained with those fixed seeds. This claim does not transfer to a fixed small starting gap. Removing the choice of omitted residue changes the bounds by at most a factor of three.

## Threefold exact growth

In the above transition, order each three-state block a,b,c and use the bit mask d+2e for the first and second folded row. The only strongly connected class with a cycle has indices (0,3,5,6,9,11), zero based. The matrix on that class is
```
0 0 0 0 0 4
0 0 0 4 0 2
0 0 0 0 2 2
4 0 0 0 0 2
0 0 2 2 0 1
0 2 2 0 1 1
```
It is reachable from the seed and primitive, so its Perron root gives the sharp exponential rate. Its characteristic polynomial is
```
λ^6−λ^5−13λ^4−24λ³−160λ²−64λ+512.
```
The exact full-transfer counts from the all-zero-bit a seed begin 1,4,24,124,692,3520,19076,100772,539608. As an integer check, start the three rows at 9,999,999; 99,999; 999, and scaled site 1. For prescribed deepest entries (1,2,4,5) explicit signed enumeration gives the first five displayed counts. At depth two the same recipe recovers Euclid's cubic; there is no need to build an exponential register of actual residue signs or heights. At arbitrary depth the rule gives an exact finite transfer and avoids asserting a closed formula for its spectral radius.

Archive distinctions: [Zeckendorf guards](https://github.com/eliottcassidy2000/math/blob/d741fe7ca7ab22e72f2521bb7ae127abe9dbb16c/05-knowledge/results/zeckendorf_guard_automaton_20261003.md) preserve a code by a small phase state; [two/three closure surveys](https://github.com/eliottcassidy2000/math/blob/d741fe7ca7ab22e72f2521bb7ae127abe9dbb16c/05-knowledge/results/two_three_closure_golden_pentagon_20261206/SURVEY.md) distinguish the number of local options from allowable compositions; [triple re-entry interfaces](https://github.com/eliottcassidy2000/math/blob/d741fe7ca7ab22e72f2521bb7ae127abe9dbb16c/05-knowledge/results/triple_reentry_interfaces_20261103/TRIPLE_ATLAS.md) separate the local state from the eventual return. The sharp rate here applies only to a single arithmetic wheel, not actual consecutive-prime runs.
