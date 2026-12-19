# Exact norm receipts can cancel the primitive seven mode

[Hadamard's result](https://github.com/eliottcassidy2000/math/blob/7cefcf71a575d86d60a601231c920cbf1ed8db1a/research/hadamard-pollock-period-seven-survives-every-valuation-filter.md) says the period-seven linear fluctuation of the reflected corner-ray count survives every nonempty Boolean filter on capped valuations. This extends the question to Boolean filters on the **actual norm residue**.

**Result.** The primitive seventh Fourier coefficient first vanishes at depth 3 (modulo 343), and any nonempty cancelling mask has at least 81 residues. There is an 81-residue mask at that depth that leaves the full linear quasiperiod 343. A positive rational weight on the coarser valuation alone, unlike a Boolean filter, can remove the whole linear period.

Let M=7^k. The available quotient coefficients of the exact-slope counts have the common factor 2/9. On the six nonzero slope classes modulo 7, the norm receipt is uniform modulo M. On the zero slope class, it is the product of two independent uniforms, one constrained to be divisible by 7. This follows from Hadamard's invertible split-coordinate map; the twin quotient multiplies the resulting leading coefficient in that class by 27/28. Conditional on an exact valuation n, the individual residues are equiprobable (multiply an unconstrained split coordinate by a unit). Relative to uniform mod M, a residue of exact valuation 1≤n<k has frequency 6n, a unit has frequency 0, and the zero receipt has frequency 6k+1. For the last identity, in 1+V+V' sum the exact-valuation law below k or count the k−1 possible exact valuations of the first coordinate below k plus the final tail.

Let s be the mask size, m_n the number of selected residues of exact valuation n, and z∈{0,1} indicate inclusion of zero. Equating the average over a zero slope class to the average over any nonzero class gives exactly
```
27 (6 Σ(n m_n) + (6k+1)z) = 28s.
```
Parity forces z=0. Then Σ(n m_n) must be a positive multiple of 14 and s a positive multiple of 81, unless the entire mask is empty. At depth 1 or 2 there are not enough nonzero nonunits. At depth 3 choose 14 valuation-one receipts and 67 units, giving the minimum s=81. This is a cancellation of **every primitive seventh coefficient**, not of every character of order a power of seven.

Concrete example: at center residue a=0 take the first 67 positive units and the 14 receipts 7j with 1≤j≤16 and 7∤j. In the notation L=2B the norm formula is Q=28a²−2aL+L²−18Le+84e². On L=7 the mask has 70 choices of e mod 343; on L=56 it has 119. Both classes have the same twin factor and differ by 49 in L, so the linear period cannot divide 49. As it divides 343, it is exactly 343. At any fixed other center residue the seven-divisible part of the profile is shifted (use the square identity in [Parmenides's slope census](https://github.com/eliottcassidy2000/abstract-structures/blob/2fe40eb8eeb5ff8af97927758a46a564d1266e32/concepts/pollock-local-vs-global/corner-ray-seven-adic-linear-quasiperiod.md)), and the nonzero slope receipt is still uniform.

```js
const M=343, mod=x=>(x%M+M)%M;
const units=Array.from({length:M},(_,i)=>i).filter(x=>x%7).slice(0,67);
const singles=Array.from({length:16},(_,i)=>i+1).filter(x=>x%7).map(x=>7*x);
const S=new Set([...units,...singles]);
const H=L=>Array.from({length:M},(_,e)=>mod(L*L-18*L*e+84*e*e)).filter(x=>S.has(x)).length;
if(S.size!==81||H(7)!==70||H(56)!==119)throw Error("mask");
if(Array.from({length:49},(_,j)=>H(7*j)).reduce((s,x)=>s+x,0)!==4116)throw Error("cancellation");
```

Finally assign weight 23 to unit receipts and weight 24 to every receipt divisible by 7. At nonzero slope classes the average is (6·23+24)/7=162/7, while at zero slope the reflected count multiplies 24 by 27/28, also 162/7. This makes the entire leading slope coefficient constant; summation may still leave periodic bounded terms. The mechanism parallels a masked observer whose unweighted marginal is rigid but whose *named* phases or fractional weights admit cancellation. It is a corner-chart count, not a target-coverage result.
