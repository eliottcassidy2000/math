# Linear-size invisible divisor packing at companion ports

The [Hardy endpoint packing](https://github.com/eliottcassidy2000/math/commit/363691b7bb418f1d4128693197a4e8c342601eda) forces (6\tau(W)-1\le\varphi(r)/2) for a cofactor to preserve exactly three representations in the large hard companion chart (r=2d+1>145, X=6dW, W\equiv1/12\pmod r). Hardy also gives arbitrarily many invisible factors by using high powers of 5. Here a pair of mixed-radix intervals makes the sufficient **prime clock size linear in the divisor count**, and works for repeated factors. Prime-input infinitude remains conditional, not a cover for Erdős #242.

## Two intervals with exactly one overlapping endpoint

Let the prescribed cofactor shape be (W=T\prod_{j=1}^m q_j^{e_j}), with (T) a distinct prime and every (e_j\ge1). Let (L=\prod_j(e_j+1)), (S=L-1), and (M_j=\prod_{i<j}(e_i+1)). In the group (G=(\mathbf Z/r)^\times/\{\pm1\}), choose a direction (a), and assign (q_j\equiv a^{M_j}\), (T\equiv w a^{-S}\pmod r), where (w=1/12). Thus the divisor addresses without (T) are (a^x) and the addresses with (T) are (w a^{-x}), each with (0\le x\le S), exactly once as formal labels. The two marked endpoints (1,W) are the two copies with (x=0).

Use the six-cell tile (C=\{1,2,4,3,6,12\}) and its quotient set (D=C/C). As in Hardy, the row stays at three if and only if the tiles on divisor addresses are disjoint except for the single collision between endpoints. For clarity, any new qualifying centered ratio has cofactor component (A/B) with (A,B\mid W) (take positive and negative exponent parts), hence gives a tile collision by solving the frozen (2,3,d) coordinates, where (d\equiv-1/2\). Conversely any extra tile collision gives a ratio other than (1,W,W^{-1}) in the cofactor component, hence a new reciprocal pair. The endpoint overlap is unique for (r>145) by clearing bounded rational products.

Within each interval a forbidden overlap is (a^n\in D), (1\le n\le S). Across intervals it is (a^n\in wD), (1\le n\le 2S). At (n=0) there is just the allowed endpoint overlap.

## A linear bound, and the composite-clock variant

If (G) contains a subgroup of prime order ℓ with ℓ (>37S+1), take (a\ne1) in that subgroup. Every relevant (n) is invertible modulo ℓ. Ignore targets that are 1 (unattainable since (a\ne1)) or outside the subgroup. As formal rational pairs of exponents of 2 and 3, (D) lies in ([-2,2]\times[-1,1]), while (wD) lies in ([-4,0]\times[-2,0]). The union has 24 formal points and each rectangle has 15. Thus at most (23S+14S=37S) directions are excluded. A safe prime (r=2d+1) has a sign quotient of prime order (d), so every such existing port with (d>37S+1) works. Since τ(W)=2(S+1), this is within a constant factor of the necessary packing size. No assertion about the spacing of safe primes is used.

There is a second route with unconditional center selection. Fix (B=11^3>145) and take (d\equiv131\pmod{420}) prime such that (r\equiv0\pmod{11^K}), where (11^{K-3}>2S). These are compatible unit conditions on (d); Dirichlet selects it. Pick (a\equiv1+B\pmod{11^K}) and a unit lift at the other prime factors of (r). Each nonidentity residue in the displayed two rectangles is nonidentity modulo sign already modulo (B): clearing denominators leaves nonzero integers of absolute value at most 145. All powers of (a) reduce to 1 there, so they cannot hit those targets. For the identity target, the order of (1+B\) modulo (11^K) is (11^{K-3}), by the binomial theorem or the lifting-the-exponent induction. In the positive range (n\le2S), no power returns to 1 or −1. Thus the detecting prime-power factor of the companion is linear in (S+1); this does not bound the least possible prime (d) in its progression.

To get actual input primes in either construction, select private primes (q_j\) in their unit classes using Dirichlet, all above (r\). Choose (T\) in the prescribed unit class modulo (r\), a unit at (d,q_j\), and in the unique class modulo 35 making (24d\prod q_j^{e_j}T-r\equiv1\pmod{840}\). For this last step take (d\equiv131\pmod{420}\) as above: (r+1) has no 5- or 7-factor, so the class is a unit, and 2,3 already give the hard phase. For a safe port not in this progression the local phase conclusion remains true, but that hard input CRT needs separate compatibility. The forms (T\) and (24d\prod q_j^{e_j}T-r\) are admissible after freezing the indicated unit conditions and oddness: all remaining primes exceed 2 and see at most two roots. Dickson supplies infinitely many inputs. The row count for any realized factorization is unconditional.

## Exact witnesses at 263

- With (a=8), the squarefree phases are (8,64,151;103) (last is (T)). Actual distinct factors (271,853,151,154747) give (P=16982438285599921); the companion count is three. The complete prime and divisor-box replay is below.
- With (a=43), (S=9) admits both radix shapes ((10)) and ((5,2)) before the (T) bit. They give phases (43;205\) and (43,122;205\), respectively. The latter explains Euler's fourteenth-December twenty-divisor prime witness as two opposite, nearly packed intervals, since (20719\equiv205\) and (5119\equiv122\pmod{263}\). At this port the **dilation family** fails for (S=10) (the source of the upper bound for unrestricted shapes is [Hadamard's independent census](https://github.com/eliottcassidy2000/math/commit/adfac4dd6b1041493ab3609147ffa95d5e4f51eb), not the dilation test).

### Integer replay

```python
from itertools import product
from math import gcd, isqrt, prod
r, d = 263, 131
C = [1, 2, 4, 3, 6, 12]
canon = lambda x: min(x % r, (-x) % r)
D = {canon(a*pow(b,-1,r)) for a in C for b in C}
E = {canon(a*pow(12,-1,r)) for a in D}
def good(a, S):
    return all(canon(pow(a,j,r)) not in E and
               (j>S or canon(pow(a,j,r)) not in D)
               for j in range(1,2*S+1))
assert good(8,7) and good(43,9)
assert not any(good(a,10) for a in range(1,r))
U = [271,853,151,154747]
P = 24*d*prod(U)-r
assert P == 16982438285599921 and P%840==1 and P%(d*r)==d*r-1
prime = lambda n: n>1 and all(n%j for j in range(2,isqrt(n)+1))
Q=1123177135291
assert all(map(prime,[d,r,*U,Q])) and (P-1)%Q==0 and Q*Q>P
assert any(pow(a,P-1,P)==1 and gcd(pow(a,(P-1)//Q,P)-1,P)==1
           for a in range(2,30))  # Pocklington
rows = [[pow(p,e,r) for e in (-1,0,1)] for p in [P,2,3,d,*U]]
assert sum(prod(row)%r==r-1 for row in product(*rows))==6
```
