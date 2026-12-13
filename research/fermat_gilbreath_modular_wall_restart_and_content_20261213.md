# Modular wall restarts: a sign-free content invariant

This extends the [odd-base K4 restart](https://github.com/eliottcassidy2000/math/blob/85e0eda73fe1d28e59ac64f439b60200f9cea716/research/fermat_gilbreath_marked_k4_even_block_restart_20261213.md) from parity to every modulus, including the odd and composite palettes used in [the wedge bridge](https://github.com/eliottcassidy2000/math/blob/32066fa9950e5a15bcc69a9ef3ec3dc3e448f723/research/fermat_gilbreath_disjoint_staircase_and_odd_product_bridges_20261213.md). Unlike that general square-residue read, the homogeneous restart needs no absolute-comparison marks.

Write D(A)_i=|A_i−A_(i+1)| for a finite nonnegative integer row A=(A_0,...,A_L), and C_j=(D^j A)_0 for j=1,...,L. For every M≥2,
```
M divides C_1,...,C_L   iff   A_0 ≡ A_1 ≡ ... ≡ A_L (mod M).
```
The right-to-left direction follows from taking differences. For the other direction, use the local implication M|D^t(A)_i and M|D^(t+1)(A)_i ⇒ M|D^t(A)_(i+1). Starting from the vertical ray at t=1,...,L, fill the entire first-difference cone one column at a time. Its base D(A) consists of multiples of M. No sign inference or field hypothesis is used.

This is an equality of integer ideals, including zero:
```
gcd(C_1,...,C_L) = gcd(A_1−A_0,...,A_L−A_0).
```
Indeed the two nonnegative gcds have exactly the same positive divisors, and the all-zero case occurs exactly together. The length truncation works at every j, so the whole running gcd profile is the same. More locally, if the first j entries of A share the residue of A_0, then C_j ≡ ±(A_j−A_0) mod M: the only possibly nonzero residue follows the shrinking right edge, and absolute values can change only its sign. Hence the first residue defect and its gcd with M are not hidden by routes. This compares the vertical wall to the top horizontal block; a separately chosen source route and its sibling tolls are different data.

Subtract the common least residue a and write A_i=a+M Q_i. The entire descendant cone, except its base, is exactly M times the cone of Q. Thus one may divide once over a common base and then recurse; no odd-prime sign sidecar is needed at this particular cut. At M=2 and odd a this is exactly the K4 even-run reset, and after dividing, the first quotient bit is still a marked Lucas XOR, not the full quotient. At M=3 the base (1,4,1,7) gives contacts (3,0,3), with content 3. Base (1,4,1,8) gives (3,0,4); the first nonzero residue remains at age 3. If M is larger than the spread of the row, the first modular condition forces literal equality; M fixed with unbounded heights does not.

Applied one row above an unsafe odd restart, alternating parents can be written as even 2u and odd 2v+1. Their child is exactly 1 iff v≤u≤v+1. Thus the needed unit-step block is a local integer interlacing condition, not merely an alternating binary parity word. At cap 3 this is the exclusion of (u,v)=(0,1) in the ordered marked K4 frame. It is not an actual-prime bound.

Direct finite cross-check: for M=2,...,9, exhaust all input words of lengths 2–5 on 0,...,7 (299,520 modulus/word pairs), comparing vertical divisibility with horizontal homogeneity and independently checking the quotient heights in every equiresidue cone. The theorem does not give a prime-side proof that the requisite restart heights are small.
