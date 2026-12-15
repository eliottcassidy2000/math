# Sharp first forbidden Pascal-hole shapes after removing repeated residues

Start with the [terminal-collar Pascal hole test](https://github.com/eliottcassidy2000/math/blob/3f7e3f8014945b62d763b84488023fa9c52d698b/research/gilbreath-terminal-collar-pascal-holes-and-quadratic-mass.md). Write L=n₀+1 and let Q be the smallest dyadic integer ≥L. Missing high columns must be independent as evaluations of binom(u,j), 0≤j<L. Repeated residues modulo Q are already prohibited. What follows is the exact **first possible dependency on distinct residues** in the full Q-residue bank (an actual clipped high-column set might not contain the extremizers).

If L=Q all Q distinct rows are independent. Otherwise put m=Q−L>0 and let B be the smallest power of two ≥m. A dependency supported on distinct residues is exactly the support of a polynomial
```
f(z) = (1+z+… in powers z^B up to z^(Q−B)) · g(z),
deg g < B,  (1+z)^(B−m) divides g(z).
```
Indeed a coefficient word f is a dependency iff its first L binomial moments are zero, equivalent to divisibility by (1+z)^L after the substitution z=1+t. Factor (1+z)^(Q−B)=1+z^B+…+z^(Q−B) in characteristic two. Since deg f<Q, dividing by that factor leaves deg g<B. Its support is copied in the same relative positions into every B-block.

Consequently the smallest number of distinct residues in a dependency is
```
Q / 2^floor(log₂ m).
```
If m=B, the minimum g is any single monomial, so the first forbidden shape is one residue in each B-block at the same offset. If m<B, the positive exponent D=B−m≤B/2 forces even weight. A two-term g=z^a+z^b works precisely when 2^v2(b−a)≥D, since that is the multiplicity at z=1 of 1+z^(b−a). Such a pair always exists (take a=0,b=B/2). These give all minimum-support dependencies. The complete exclusion remains: a set of distinct hole residues is permitted by the direction test iff it does not contain the full support of *any* such nonzero repeated word, not just the smallest ones.

For example at L=1537 and Q=2048 one has m=511, B=512, D=1. The first dependency on distinct residues consists of eight holes: two offsets repeated in each of four 512-blocks. At L=1536 it is four holes at the same offset in those blocks. This describes exactly which near-cutoff shapes fail the Pascal direction read. It does not assert such shapes appear in actual prime collars or prove Gilbreath.
