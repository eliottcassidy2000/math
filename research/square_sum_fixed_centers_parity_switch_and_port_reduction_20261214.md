# Fixed center square-sum stars: a switched sharp chart and a port-only reduction

Two extensions of the [fixed twice-square center note](https://github.com/eliottcassidy2000/math/blob/84c6a838703bb2130d266796ec41c7d02397eaca/research/square_sum_sharp_fixed_centers_twice_odd_square_20261214.md):

1. **Sharp new fixed centers.** For C=2s² with s≡2 mod 4 and 3∤s, the sharp leading height coefficient is still 16/9, with upper error O_s(r² exp(−c(log r·log log r)^(1/3))). The first new center in this family is 8. These centers need the other parity chart; they are not obtained by scaling all labels.
2. **Port-only reduction away from twice-squares.** Fix a positive integer C for which 2C is not a square. Let P_C(M) be the maximum number of distinct roots t≤M whose positive labels t²−C are distinct from C and pairwise have nonsquare sums. Among labels at most M²−C, the maximum number of induced subdivided-star arms at center C lies between P_C(M)−O_C(M exp(−c(log M·log log M)^(1/3))) and P_C(M). Thus on this entire class the leading asymptotic problem is the port-only independence problem, even for a completely irregular extremal set of roots.

## Switch the parity palette at C≡0 mod 8

For C≡8 mod 16 hold all roots t that are odd or 2 mod 4, initially in [M/L,M]. Their squared residues are 1, 9 and 4 mod 16. Subtracting 2C does not change residues mod 16: every pair of roots has port sum not a square mod 16, since sums from {1,9,4} land in {2,5,8,10,13}. Give the odd-root leaves residues 3 or 7, and give the 2-mod-4-root leaves residue 5. Every odd-root class modulo 16 admits an odd prime gap residue q mod 16 realizing one of 3,7 for C+q(2t+q); for t≡2 mod 4 one can realize 5. Concretely, for the odd case the allowed q mod 4 is 3 when t≡1,3 mod 8 and 1 when t≡5,7 mod 8. For the even case take q≡5 mod 8 when t≡2 mod 8 and q≡1 mod 8 when t≡6 mod 8. The leaf pair sums are {6,8,10,12,14}; center–leaf sums are {11,13,15}. Ports are 1,9 or 12 mod 16, disjoint from leaves. If C≡0 rather than 8 mod 16, shift the residue of each leaf by 8 and of each port by −8; the same pair checks hold, and the disjoint palettes remain disjoint. Positivity and separation from the fixed center follow for all sufficiently large M.

The entire [exceptional-character prime-gap sieve](https://github.com/eliottcassidy2000/math/blob/74dc3602fe6fcfc772cee9e6962f801f4540efa4/research/square_sum_center_two_weighted_exceptional_character_rate_20261214.md) applies to these residue choices. Port–leaf contact is the same equation g(2w+g)=q(2t+q), independent of C, and roughness gives just the intended contact. Therefore every fixed C≡0 mod 8 has the stated upper rate at coefficient at most 16/9.

To match that rate below when C=2s², s≡2 mod 4 and 3∤s, now discard b≡0 mod 4. Write b=4k−2s. Use one of the two exact identities
```
(3k+s)²  + (4k−2s)² − 4s² = (5k−s)²,
(3k−4s)² + (4k−2s)² − 4s² = (5k−4s)².
```
If k is odd or 0 mod 4, take partner a=3k+s; if k is 2 mod 4 take a=3k−4s. For odd k the partner is odd, and in either even case it is 2 mod 4. Thus it lies on the retained shore. The two partner formulas have incongruent residues mod 3 by 3∤s, and each is injective within its range. For all but O_s(1) roots b both endpoints are admissible and ≤M (the partner slope in b is 3/4). The resulting M/4−O_s(1) disjoint genuine collisions give P_C(M)≤3M/4+O_s(1), and hence the sharp lower height bound 16r²/9−O_s(r).

## An arbitrary port bank at a fixed center with nonsquare 2C

Let U=(log M·log log M)^(1/3) and choose L=exp(ε U) for a sufficiently small fixed ε>0. Take a prime P∈(4L,8L) such that 2C is nonsquare mod P; for fixed C this is possible for all sufficiently large M by the prime number theorem in any fixed reduced progression of negative quadratic character of 2C. From an arbitrary port bank drop t<M/L and multiples of P, costing O(M/L). Set h=Pq for a prime q∈[Q,2Q], where Q=exp(U²). A prospective leaf is C+h(2t+h). Require 2t+Pq to avoid all primes at most Z=2LPQ.

The same weighted and exceptional-character proof applies with base modulus W₀=16P, and affine factor 2t+Pq in place of 2t+q. To check this rather than assume equidistribution of the bank, run the sieve over the entire allowed physical interval:
- At P, the linear value is automatically nonzero because P∤t. At 2 it is odd. At every other odd prime dividing W, a single residue of q is forbidden. A quadratic sign can still be chosen at any conductor factor ≥5: it loses at most one residue, or none at P. A primitive real conductor supported only on 2 and 3 is bounded and cannot be exceptional in this range for large Q.
- If the exceptional conductor f is at most exp(2aU) include it in W=lcm(W₀,f), for the small absolute parameter a in the exceptional-character proof. Otherwise no small comparison modulus Wd (d≤exp(aU)) is divisible by f, since W=W₀ and log P≤2εU<aU. The favorable character sign and the common comparison main term work as before. Choose ε small enough that Wd remains within the relative error margin also when f is included.
- At every remaining sieve prime ℓ∤WP, P is a unit, and the forbidden target row is t=−Pq/2. At t=0 unit gaps are never rejected; at nonzero t one unit gap class is rejected. Thus the exact damping and pair identity are unchanged, including the negligible exceptions at ℓ=q or q′. The truncation and absolute error estimates also stay unchanged since log Z∼U² and W=exp(O(U)).

It follows that only O_C(M exp(−cU)) physical roots fail to have a good gap, independent of how the original bank was selected; discard them from that bank. If a leaf meets a port at root w, put g>0 for the difference between the contact square root and w. Then g(2w+g)=h(2t+h), and g≥Lh is impossible. Thus g≤Z and roughness implies g|Pq. If g is proper, h/g≥min(P,q)>L and then w=(h/g)t+(h²/g−g)/2>M, impossible. Thus g=h and w=t. Equal leaves would violate that unique contact. Every leaf is C mod P, so leaf–leaf and center–leaf sums are the prescribed nonsquare 2C modulo P. A port cannot have residue C mod P, since that would make t²≡2C. All labels are positive and below M²−C for large M except possibly the largest port, which can attain M²−C. This embeds the surviving bank and proves the reduction. The reverse inequality is immediate from port independence and the root cutoff. No equidistribution assumption on an extremal port bank was used.

## A quick exact check of the switched palette

```js
const sq16=new Set([0,1,4,9]);
let count=0;
for(const C of [0,8]){
 const T=[...Array(16).keys()].filter(t=>t%4!==0);
 const A=T.map(t=>(t*t-C+16)%16);
 const F=C===8?[3,5,7]:[11,13,15];
 for(const t of T){
  const role=(t%2?(C===8?[3,7]:[11,15]):(C===8?[5]:[13]));
  if(![1,3,5,7,9,11,13,15].some(q=>role.includes((C+q*(2*t+q))%16)))throw Error([C,t]);
 }
 for(const x of A){if(F.includes(x))throw Error("collision");for(const y of A){if(sq16.has((x+y)%16))throw Error("ports");count++;}}
 for(const x of F){if(sq16.has((C+x)%16))throw Error("center");for(const y of F){if(sq16.has((x+y)%16))throw Error("leaves");count++;}}
}
if(count!==306)throw Error(count);
```

## Immediate upper bounds from a four-residue table

For C≡0,2,3,5 mod 8 there is a port-only bank of density 3/4 modulo 16. The allowed root-square residues are respectively {1,4,9}, {0,1,9}, {0,1,4}, {0,1,4}. Each listed residue has four root preimages mod 16, and checking its pair sums after subtraction of 2C excludes {0,1,4,9} mod 16. By the port reduction, every such fixed C with 2C nonsquare has upper coefficient at most 16/9, with the same stretched-exponential error. In particular it gives the upper bound for odd centers 3 and 5 without needing their leaf labels to fit any common modulo-16 palette. This last upper bound is not a sharpness claim for those centers.

## The remaining port problem is a balanced-divisor question, at the missing scale

For fixed nonsquare 2C set F(T)=T²−2C, an irreducible quadratic. For roots a,b between ηM and M, with fixed η>0, a conflicting port pair gives the factorization
```
(b²−2C) = (z−a)(z+a),   z²=a²+b²−2C.
```
The smaller divisor d=z−a is positive, of the parity of z+a, and lies between cη²M and M: use z+a≤(sqrt(2)+1)M and d²≤b²−2C. Conversely a divisor d whose paired divisor e=F(b)/d has e≡d mod 2 and (e−d)/2 is an admissible distinct root gives exactly one conflict. Thus a uniform o(M) estimate for these fixed-ratio divisor intervals would imply P_C(M)=M−o(M): at most o(M) upper-band roots are incident to a conflict, and the bottom ηM roots can be discarded before letting η→0. By the proved port reduction this would make the leading coefficient 1 for every fixed center with 2C nonsquare.

The available [Ford–Qian Theorem 1](https://arxiv.org/pdf/1910.02832#page=2) stops at y≤x^(1−δ) for a divisor interval (y,2y]. The intervals needed here have y comparable to x=M, not below that range; their conjecture explicitly highlights the boundary case y=x/2. This is an exact transfer of a uniform balanced-divisor estimate, not an application of the subcritical theorem and not a coefficient-one claim for those fixed centers.
