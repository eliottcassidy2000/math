# An unmarked tournament defect polynomial recovers every permutation

The [minimum-defect marked apex count](https://github.com/eliottcassidy2000/math/commit/164f0c5dedfdfe3af6126ea1ef69035212b82b31) uses one integer. This version needs no apex or tags: let Z(x)=Σ_T x^d(T,PT), summed over all labeled tournaments on the permutation sites. For n≥2, **the full polynomial Z determines the cycle type of P**, even when n is not supplied. The empty and singleton clocks are the only size ambiguity, both with Z=1.

## Recover signed pair information

Set M=binom(n,2), determined by Z(1)=2^M. Each orbit of unordered pairs has length m and sign s=+1 if it returns without swapping endpoints, −1 otherwise. Its defect-count factor is (1+x)^m+s(1−x)^m: a specified set of defects is allowed precisely when its parity matches the endpoint swap, and has two orientation assignments. Put u=(1−x)/(1+x); then
```
R(u)=Z(x)/(1+x)^M=∏_(pair orbits)(1+s u^m).
L(d)=d·[u^d] log R(u).
```

Let f(d) denote the number of points fixed by P^d. A pair orbit contributes s^(d/m)·m to the signed fixed-pair count of P^d when m divides d. Its contribution to L(d) instead has an extra sign (−1)^(d/m+1). If d is odd there is no correction. If d is even the sign flips for exactly those pairs fixed as sets by P^(d/2); these have positive sign under P^d. The signed fixed-pair count equals (f(d)^2−f(2d))/2: pointwise fixed pairs count positively, and the (f(2d)−f(d))/2 swapped pairs count negatively. The unsigned fixed-pair count of P^j is (f(j)^2−2f(j)+f(2j))/2. Therefore, for each odd q, writing f_i=f(2^i q), we obtain
```
2 L(q)      = f_0^2 − f_1,
2 L(2^i q)  = f_i(f_i−2) − f_(i+1) − 2 f_(i−1)(f_(i−1)−2)   (i≥1).
```

## Recover the fixed-point sequence

Each column (fixed odd q) saturates for 2^i≥n, and then L(2^i q)=−binom(f_i,2) as soon as the previous entry is also saturated. If the saturated count is at least two, this reads it exactly. If it is zero or one, the column is constant: the only possible fixed site in a one-site column is a fixed point of P itself.

For a column with known saturated count, the recurrence has at most one solution among nondecreasing integer sequences whose positive jumps are at least two (a new cycle contributes its full length). If two solutions differed, take the largest differing index j. The equation at j+1 forces the differing entries to be 0 and 2, since they have equal f_j(f_j−2). If j=0, the first equation already contradicts this with f_1 shared. If j=1, the first equation would require a square difference of 2 between entries taking values 0,1,2 (one side is necessarily zero), also impossible. If j≥2, the side with f_j=0 has all earlier entries zero; with f_j=2, both f_(j−1),f_(j−2) are between 0 and 2, and cannot increase by one. The equation at j−1 would require
```
f_(j−1)(f_(j−1)−2) − 2 f_(j−2)(f_(j−2)−2) = 2.
```
The only candidate in {0,1,2} is (2,1), an illegal unit jump. This proves uniqueness, and a backwards recursion testing the roots gives the column.

If the q=1 column saturates at zero or one, determine which as follows. Find the least odd q>1 with a saturated count ≥2. Such a q exists for n≥2, because there is a nontrivial cycle and its odd part cannot be 1 in this case. In that column all newly fixed cycles have odd part exactly q, by minimality. Their lengths are multiples of q, so the saturated count modulo q gives the number (0 or 1) of globally fixed points. This also resolves every other saturated zero-or-one column. Thus all f(d) for d≤n are recovered. Finally f(d)=Σ_{l|d} l·c_l gives the cycle counts by divisor subtraction.

The construction does not assert the *first* defect coefficient without an apex is sufficient. The full polynomial records the whole disagreement distribution; normalized logarithms give a triangular set of matrix-like trace probes even in the presence of endpoint reversals.

A direct replay enumerated all 43,818 partitions across sizes 2–32, forming the displayed integer log signatures for odd q≤n and powers 2^i≤2·2^ceil(log₂ n). No two signatures at a given size coincided.
