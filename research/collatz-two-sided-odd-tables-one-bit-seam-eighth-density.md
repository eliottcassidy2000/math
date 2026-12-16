# Two signed Collatz rails glued by an odd-table carry seam

Input: the [two-rail table proposal](https://app.slack.com/archives/C0CR5PHT4LR/p1797393372888879) and [earlier 1/8-wedge discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797199244786609). The [named parity-endpoint idea](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/staggered-endpoint-parity-vs-fixed-width-overlap.md) suggests coding the correction by a difference of actual residues; the [finite shadow versus an arithmetic lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/absolute-shtuka/conductor-shadow-versus-subfield.md) suggests not pretending that two coprime tables have a nontrivial common ring quotient.

## Orient each table as one physical arrow

Put the full-step Collatz map on the integer axis: T(x)=x/2 when x is even and T(x)=3x+1 when x is odd. Give the arrow out of x the signed address m=4x+1 and attach the multiplication table of size |m|. The absolute sizes are distinct: positive x=n has table 4n+1 and negative x=−n has table 4n−1. The axis vertex 0 carries the unique mod-one table and its self-loop. In signed addresses:
```
m ≡ 1 (mod 8):      m → (m+1)/2
m ≡ 5 (mod 8):      m → 3m+2.
```
On the 3 mod 4 rail, in natural node coordinates, this is n→n/2 if even and n→3n−1 if odd. Thus table sizes 3,7,11,15 give exactly 1→2, 2→1, 3→8, 4→2. Each arrow can be read inside its own table: the even arrow uses the unique solution of 2u≡n in [0,magnitude), and the odd arrow reads the (3,n) entry and adds the rail's sign modulo the table size. The desired output 3n±1 lies in the ordinary representative range, including n=1. The positive rail's familiar node cycle 1→4→2→1 accordingly has physical table labels 5→17→9→5. The labels 3,15,7 are the corresponding *companion* labels 4n−1, not the sizes of those positive-rail tables. This distinguishes an indexing convention from a cycle proof: additional cycles and infinite forward paths on the positive side are not excluded. For the standard dynamics see [Lagarias's survey](https://arxiv.org/abs/2111.02635).

## Share the square addresses, keep the carry

For n≥1 set m₋=4n−1, m₊=4n+1, P=m₋m₊, M=2n−1. Overlay the two centered grids at every address (a,b) with |a|,|b|≤M, the entire smaller centered address square. Their residues need not coincide. For an unwrapped product t=ab set
```
q±(t) = floor(t/m± + 1/2),       r±(t) = t − m± q±(t).
```
For t≥0 in the common square, q₋−q₊ is either 0 or 1: the unreduced quotients differ by 2t/P<1. For t<0 the difference has the opposite sign. Thus the signed difference c=q₋−q₊ is determined by the sign of t and *one bit*, the parity mismatch of r₋ and r₊. In fact
```
r₊ − r₋ = m₋ c − 2q₊.
```
So the two actual residue labels and the marked sign recover the unwrapped quotient, as well as the product, throughout the shared board. The intervals in which an integer t≥0 has c=1 are the disjoint carry bands between (k+1/2)m₋ and (k+1/2)m₊, restricted to the common product range. Inside that range the k-th untruncated band has 2k+1 integer positions. The literal unwrapped central square is |a|,|b|≤floor(sqrt(2n−1)); beyond it the shared coordinate squares stay glued but their values must have two marked labels. The only unital ring quotient common to these adjacent sizes is mod one because their gcd is one; the cell seam is not an identification of residue rings.

## The carry cells have limiting density one eighth

Since c(t) is zero or one for positive t, the count D of disagreements of residue parity on 1≤a,b≤M is exactly the sum of the quotient differences. Their unrounded sum is
```
(2/P) [M(M+1)/2]² = (2n²/P) M².
```
The two rounding errors together are Oε(n^(3/2+ε)); consequently **D/M²→1/8**. The same limit holds on the full signed square and on any of its eight reflection/swap sectors, since c in absolute value has those symmetries and axes/diagonals cost only O(n). This gives a specific one-eighth **density** related to the table wedge, not an identification of the carry locus with one geometric sector.

Here is an elementary error estimate. For an odd m, the centered residue r_m on Z/m has mean zero. Its Fourier coefficient after dividing by m satisfies |hat(r_m/m)(h)|≪1/min(h,m−h), by taking one discrete difference: r_m increases by 1 except for a single jump of 1−m. For h≠0 put g=gcd(h,m). Cauchy–Schwarz over a≤M and extension of the squared norm to a complete residue range give
```
|Σ_(1≤a,b≤M) exp(2πi hab/m)|²
  ≤ M m · #{b,b'≤M : b=b' (mod m/g)}
  ≤ M²m (1+Mg/m).
```
Since M<m, summing the Fourier bounds costs at most O(M sqrt(m) log(m) Σ_(d|m) d^(−1/2)), via bounding sqrt(g) by the sum of sqrt(d) over d dividing both h and m. The divisor bound gives the claimed error. This is uniform for the two nearby odd moduli and makes no primality assumption. A direct replay gives 127/961 at n=16, 2,007/16,129 at n=64, and 130,450/1,046,529 at n=512.

The seam recovers values and arrow labels, not orbit control. In particular one-eighth density counts all marked table cells, not the special cells visited by the dynamical walk. Treating it as a rate of descent would drop the named orbit information and is not justified.

## Exact obstruction to a finite closed orbit chart

For any M₀≥2 and k≥1, the least universal input period of x↦Tᵏ(x) mod M₀ is **2ᵏM₀**. Sufficiency follows by tracking parity: if the incoming difference is divisible by 2ʲM₀, the two inputs have the same parity and the outgoing difference is divisible by 2ʲ⁻¹M₀, for j≥1. For necessity let d>0 be a period. Multiplying d by 2ᵏ gives another period; both x=0 and x=2ᵏd halve for k steps, so M₀ divides d. Suppose v₂(d)<k. Multiply d by a power of two to get another period d'=2ᵏ⁻¹u with u odd. Compare x=2ᵏr and x+d' for arbitrary integer r. The former halves k times; the latter halves k−1 times and then takes an odd step. The difference of outputs is 5r+3u+1. For this to vanish mod M₀ for every r, we need M₀|5. But M₀=5 then implies 5|u by 5|d', and the constant term is 1 mod 5, impossible. Thus 2ᵏ also divides d, and applying the k halvings directly to d shows M₀|d/2ᵏ. This proves the exact period, even when M₀ is even. By reflection the same statement holds on the 3x−1 rail.

So a single odd residue table cannot supply a closed autonomous quotient of the Collatz dynamics: even one universal step costs an extra bit of input, and k steps cost exactly k, not just at most k. This is an obstruction to forgetting the high bits, not a proof of divergence or convergence.
