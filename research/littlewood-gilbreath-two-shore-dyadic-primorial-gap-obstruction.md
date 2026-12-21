# Fixed two-shore gap spacing cannot support long constant runs

[Cauchy's two-shore construction](https://github.com/eliottcassidy2000/math/blob/d6f00a2456c5a3510bbec5ce549c1d0fabcae6bb/research/cauchy-gilbreath-two-shore-positive-runs-at-every-depth.md) realizes a constant positive depth-d run under Dickson by taking large affine spacing. Here is an unconditional obstruction to using **fixed spacing** in that same carrier. Use n retained offsets 2Mi+2c b_i (0≤i<n), with M>c≥1 and binary b_i. Assume a literal run c at depth d in half-gap units. Then D^d b=1 modulo two. Call the offsets admissible if they miss some residue at every prime. This is necessary for arbitrarily high prime translates; for a specified translate the argument applies at every tested prime smaller than the least retained site.

For general d, let P be the least power of two strictly larger than d. The input extends P-periodically by the recurrence. Every odd prime p≤n/P divides M if the offsets are admissible: otherwise the first p members of any one P-phase cover all residues mod p. This alone precludes arbitrarily long runs at fixed M.

## Sharper dyadic-depth obstruction

Now suppose d is a power of two, at least two. Then b_(i+d)=1−b_i on the extension. Write
```
X=floor((n+1)/(d+1)),  Y=floor(n/d).
```
For an admissible tuple:

1. Every odd prime p≤X divides M.
2. All odd primes p≤Y not dividing M lie in **one signed residue class {r,−r} modulo 2d**.

For the proof, fix an odd p not dividing M. After any translation the two values b=0,1 give two potentially vanishing index classes j_0,j_1 modulo p. If p divides c the classes coincide: any occurrence in that class is fatal, so admissibility already fails for n≥p.

Otherwise the classes are distinct. Any index class with d+1 occurrences contains both bit values: its first and (d+1)-st indices differ by dp, congruent to d modulo 2d. If n≥(d+1)p−1, all but at most one class have at least d+1 occurrences, so at least one of the two vanishing classes is fatal. This proves (1).

If instead n≥dp and admissibility holds, both offending classes contain at least d occurrences and must each be constant (with the opposite bit to the one they forbid). So b in phase order with increment p is a **square wave**, d equal bits followed by d equal opposite bits. In fact d consecutive equal bits force the other d by antiperiodicity. If b is a square wave along both p and q, express the q-step as u=q/p mod 2d in the coordinate where the p-step is one. The cyclic transition count of a half-interval under shift u is 2min(u,2d−u). It must be two, so u=±1. This proves (2), including when the only unabsorbed prime is unique. This named phase argument does not require an assumption about independent residues.

For example with d=8 and n=824, 101 and 103 are both ≤Y, and they are not equal up to sign mod16. At least one must divide M. The separate threshold (1) does not reach either prime.

## Quantified cap consequence for this carrier

By the [prime number theorem in fixed arithmetic progressions](https://www.cambridge.org/core/journals/compositio-mathematica/article/abs/pretentious-multiplicative-functions-and-the-prime-number-theorem-for-arithmetic-progressions/9DBD8AD24A0FC3DCE55B113B4540F22), the total log mass in any signed pair of odd residue classes mod 2d is asymptotically 2/d of the mass in an interval with fixed proportional endpoints. All primes up to X, and all but one signed pair of the primes in (X,Y], must divide M. Thus at fixed dyadic depth as n grows,
```
log M ≥ X + (1−2/d)(Y−X) + o(n)
      = (1−2/[d(d+1)]) n/d + o(n).
```
When the full raw period is present, both bit transitions occur, so the maximum half-gap in this carrier is M+c. Hence a long conditional run built *this way* demands exponentially growing maximum half-gaps in its run length at fixed depth. This does not rule out a different construction under a fixed cap, does not bound actual-prime bulk runs outside the two-shore model, and does not concern the leading column.


## Stronger non-dyadic bound: every small prime is forced

If d is **not** a power of two, put P=next power of two strictly above d, so d>P/2. Then all odd primes p≤floor(n/d) divide M. Indeed for a prime p not dividing M each of the two forbidden index classes now has at least d occurrences. As before, p dividing c gives an immediate collision, and otherwise avoiding a collision requires d consecutive phase values all zero in one p-step class and d consecutive phase values all one in the other. Since odd p permutes the P phases, each such set has d distinct phases in the *same* cyclic tape. They would have to be disjoint, impossible because 2d>P. Thus the finite primorial obstruction in non-dyadic depth gives the stronger asymptotic log M≥n/d+o(n) at fixed d. The signed-class exemption is genuinely a dyadic case: only there can the two forced phase sets fill complementary halves exactly.

One can see the coarse all-depth bound directly without a period argument. For odd p the difference with step p satisfies
```
(1+E^p)^d b = (1+E+...+E^(p−1))^d D^d b = 1
```
over F2 wherever the stencil lies inside the finite tape. Thus d+1 successive visits to either forbidden index class cannot be monochromatic, at every depth. The dyadic signed-class result and the non-dyadic disjointness result identify what happens at the sharper threshold of d visits.
