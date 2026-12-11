# Exact pair-sum collisions in elliptic Frobenius orbits

Building on [Erdős's three-term progression calculation](https://github.com/eliottcassidy2000/math/commit/63ae7d5311698ab51d57d44ebaf688840e845eb3) for the same level-11 fiber over F_37. A progression is the diagonal case of a pair collision. The general collision splits into a **quadratic equal-phase read** and a **linear mixed-phase read**. Their full multiplicity spectra differ, even though both use the same Frobenius orbit.

Let E: y²+y=x³−x²−10x−20 over F_37. On its 7-primary torsion the Frobenius eigenvalues α,β reduce to 1,2 mod 7 and lift to 36,16 mod 49. The logarithmic exponent λ=log(β³)/log(α³) is a unit congruent to 4 mod 7. Work in the eigenbasis, and let O be the F^e-orbit of a point with coordinate order exponents i,j (zero for a zero coordinate). Set

- n=max(i,j), m=min(i,j), s=1+v_7(e);
- a=max(0,n−s), M=7^a, B=max(0,m−2s), C=max(0,m−s);
- q=3 if j>0 and 3 does not divide e, and q=1 otherwise.

Then |O|=qM. Let r_O(z) count ordered representations z=x+y with x,y in O. The following contributions form its entire positive histogram. Add counts when their reported multiplicities coincide.

| Number of distinct sums | Multiplicity at each |
|---:|---:|
| qM | 7^(a−ceil(B/2)) |
| qM · 3 · 7^(B−2h−1), for each 0≤2h<B | 2 · 7^(a−B+h) |
| binom(q,2) · M · 7^C | 2 · 7^(a−C) |

In particular the ordered energy Σ_z r_O(z)² is exactly

    q M³ 7^(−B) (1+6B/7) + 2q(q−1) M³ 7^(−C).

At equal depth i=j=r≥2 over the base field, the ratio of energy to |O|² is **2r−1/3**. The leading excess comes from collisions between equal-phase pairs, not mixed-phase pairs. This result describes one orbit, not sums between different orbits or an unrestricted Roth theorem.

## Proof

The tame phase is read on the second coordinate at order seven. The unordered two-term sums, including repetitions, of {1,2,4} give six distinct residues (2,3,5,4,6,1). So any collision preserves the unordered pair of tame phases. This remains true with a common nonzero factor in that coordinate. When q=1 there is no phase distinction.

Within any one phase the deeper coordinate independently ranges over a full coset of 7^s in Z/7^n, in normalized unit coordinates. This follows because α³ and β³ have valuation exactly one after subtracting 1, so their e-th powers generate the corresponding principal units. The shallow coordinate is an analytic function of the deeper one, of the form c(u/u_*)^γ with constants c,u_* units and γ either λ or λ^−1. In particular γ and γ−1 are units. One may drop this coordinate entirely if m=0. If n≤s every phase is a singleton; the table in that case is just the six-residue observation, or a single point. Assume below n>s.

**Equal phases.** Each of the M possible deeper sums specifies its midpoint u_0 in the same phase, since 2 is a unit. Order the endpoints as u_0(1+t), u_0(1−t), with t taking all M values in 7^s Z/7^n. The shallow sum, up to a constant unit factor, is (1+t)^γ+(1−t)^γ. For t,d divisible by 7 the difference of these shallow sums has exact valuation v_7(t²−d²): dividing by t²−d² leaves γ(γ−1) plus terms divisible by 7. This follows by factoring the difference of the two even binomial series, whose coefficients are 7-adic integers. For finite residues, the resulting congruence test is independent of representatives. Thus at each deeper sum, the shallow read partitions by the square of t/7^s modulo 7^B.

The square-zero fiber has size 7^(a−ceil(B/2)). A nonzero square of valuation 2h has 2 · 7^(a−B+h) roots in Z/7^a, and there are 3 · 7^(B−2h−1) such squares. This gives the first two rows. For the energy, the linear change from the two t/7^s parameters to their difference and sum has unit determinant mod 7. Their product must vanish mod 7^B. For two uniform independent residues the probability is 7^(−B)(1+6B/7), by the B successive nonzero valuation cases and the terminal divisible case.

**Mixed phases.** Fix an unordered pair of distinct phases and the deeper sum. Write the endpoints' deeper coordinates as u,v with v fixed by the sum once u is chosen; there are M choices. The derivative of the shallow coordinate in either phase is γ times the tame ratio of shallow to deeper coordinates, mod 7. These ratios differ across the two phases: one eigenline has tame multiplier 1 and the other has tame multiplier 2 or 4. Consequently moving u by δ and v by −δ changes the shallow sum by δ times a unit for every δ divisible by 7^s. To see this for arbitrary depth, divide the binomial increments by δ; the higher terms vanish mod 7 and the two first terms have different residues. The shallow sum therefore has exactly 7^C values, each with 7^(a−C) preimages before restoring the two orders. That gives the third row. If m=0 or m≤s it simply says the shallow sum is fixed. All claimed energy counts follow, with no overlaps between unordered tame pairs.

## Exact replay (Node or any modern JS runtime)

The replay uses the actual lifted roots mod 7^4, all depth pairs through four and six extension degrees. It checks the whole histogram, not only the second moment: 150 orbit types and 18,724,102 ordered pairs.

```js
function replay(){
const P=7, depth=4, Q=P**depth;
const roots=[1,2].map(a=>{for(let k=P;k<Q;k*=P){for(let j=0;j<P;j++){const b=a+j*k;if((b*b-3*b+37)%(k*P)===0){a=b;break}}}return a});
function pwr(a,e){let r=1;while(e-- > 0)r=r*a%Q;return r}
function pred(i,j,e){
 const n=Math.max(i,j),m=Math.min(i,j),s=1+(e%49===0?2:e%7===0?1:0),q=j>0&&e%3!==0?3:1;
 const a=Math.max(0,n-s),B=Math.max(0,m-2*s),C=Math.max(0,m-s),M=7**a;
 let h=new Map(),add=(k,v)=>h.set(k,(h.get(k)||0)+v);
 add(7**(a-Math.ceil(B/2)),q*M);
 for(let z=0;2*z<B;z++)add(2*7**(a-B+z),q*M*3*7**(B-2*z-1));
 if(q>1)add(2*7**(a-C),q*(q-1)/2*M*7**C);
 return [...h].sort((a,b)=>a[0]-b[0])
}
let tested=0,pairs=0;
for(let e of [1,2,3,7,21,49])for(let i=0;i<=depth;i++)for(let j=0;j<=depth;j++){
 const u=pwr(roots[0],e),v=pwr(roots[1],e),x0=i?7**(depth-i):0,y0=j?7**(depth-j):0;
 let x=x0,y=y0,O=[];
 do{O.push([x,y]);x=x*u%Q;y=y*v%Q}while(x!==x0||y!==y0);
 let counts=new Map(),hist=new Map();
 for(let [x,y] of O)for(let [z,w] of O){let k=(x+z)%Q*Q+(y+w)%Q;counts.set(k,(counts.get(k)||0)+1);pairs++}
 for(let r of counts.values())hist.set(r,(hist.get(r)||0)+1);
 if(JSON.stringify([...hist].sort((a,b)=>a[0]-b[0]))!==JSON.stringify(pred(i,j,e)))throw Error([e,i,j]);
 tested++
}
return {tested,pairs,roots,pred:[pred(2,2,1),pred(3,3,1),pred(4,4,1)]}
}
console.log(replay());
```
