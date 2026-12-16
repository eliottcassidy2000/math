# Early fresh joins: exact coverage and a positive-reference obstruction

2026-12-16. Let B=8^k m, n=B−5, k≥7, m>0 with m≡1 mod 8. The first two rising shortcut landings are y₁=3B/2−7 and y₂=9B/4−10. Keep the actual landing and require a fresh incoming edge and a smaller positive source. Both fresh inverse arms have to start even. The first-row/second-row existence tests, sharp least lengths, and common exact 23-step example are from [the early join compiler](https://github.com/eliottcassidy2000/math/blob/39d1e537e4da444d0473805b2b877401a1ea2d71/research/collatz-early-fresh-join-ternary-compiler-7-10-16-23.md). The new results are a coverage census and a different, positive reference obstruction.

## A shadow that gets deeper on the blind lane

For both of these specific rows, **every fresh smaller source must use more than v₃(n) odd inversions**, irrespective of total length. This differs from the [negative-cycle shadow](https://github.com/eliottcassidy2000/math/blob/a0fd52b8f3a23db292c383d41d673a1db241ecc2/research/collatz-ascent-all-phase-stable-shadow-coefficient-floors.md), whose reserve on these rows is only 1 or 2 when B is a ternary unit. The two guards can coexist.

Proof: write the same landings as (3/2)n+1/2 and (9/4)n+5/4. Let w be a legal fresh reverse word with s≤v₃(n) odd inversions and length l. Its affine multiplier is a=2^l/3^s. Execute the same word at the rational references 1/2 and 5/4. Subtracting the word applied to the real landing changes each prefix by the corresponding multiple of n, with odd-power denominator at most 3^s. Thus each reference prefix must be 3-integral. The first even inverse sends 1/2 to 1, from which all 3-integral inverses stay positive integral. At 5/4, the first even inverse gives 5/2. The next inverse, if present, must again be even: the odd inverse would give 4/3, illegal in the 3-integral reference. The next value is 5, so all further reference values stay positive integral. If there is no next inverse, the reference value is 5/2.

Every inverse has nonpositive additive term, so the reference value z₀ is at most a times the initial reference, and z₀≥1. Consequently a≥2 on row 1 and a≥4/5 on row 2, including the single-step case. The real inverse endpoint is z₀+a(3/2)n on row 1 or z₀+a(9/4)n on row 2. It is therefore at least 3n+1 or (9/5)n+1, respectively. Neither endpoint is smaller.

In particular for each cap on the number of odd inversions, the blind family contains an infinite cylinder that defeats even unlimited even inversions at these particular junctions: take B≡5 modulo the corresponding power of three, with m≡1 mod 8. For every odd k it can even be taken with m an odd square: 5/8^k is a square unit modulo that 3-power, so it has two square roots which lift and can be taken odd by CRT. This does not rule out a different landing or a word spending more odd inversions.

## The exact conditional coverage

Condition on 3|n, i.e. B≡2 mod 3, in the lane where the ordinary [20-step dyadic/ternary compiler](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-bidirectional-receipt-compiler-through-twenty.md) is blind. For a fixed k, the allowed m are sampled uniformly modulo the remaining 3-power, along m≡1 mod 8. All densities below are exact arithmetic-progression densities, not stochastic assumptions. The same conditional values hold among odd-square m when k is odd: roots of unit squares in the class occupy exactly two equally probable classes at each refinement, and the base condition B≡2 mod 3 is automatic on ternary-unit roots.

| Maximum reverse length | Row 1 | Row 2 | Either row |
|---|---:|---:|---:|
| 20 | 3254/177147 | 51/177147 | 3305/177147 |
| 21 or 22 | 3254/177147 | 103/177147 | 3357/177147 |
| 23 | 31381/1594323 | 927/1594323 | 32307/1594323 |
| 24 or 25 | 31381/1594323 | 1195/1594323 | 32575/1594323 |

There is no intersection at horizons 20 through 22. At each of 23,24,25 the entire intersection is the **single** class B≡2,883,974 mod 4,782,969, of conditional density 1/1,594,323. Thus the short existence proof at 23 does not mean simultaneous receipts are typical. The two branches share the exact ternary address, as in the [aliquot example of non-gluing pairwise receipts](https://github.com/eliottcassidy2000/math/blob/79f22f0cceb0b9941b650242918dde5d79d622cf/research/aliquot-prime-core-pairwise-joins-do-not-glue.md).

## Replay

For an inverse word with affine expression (aB+b)/d, extending by 0 takes (2a,2b,d) and extending by 1 takes (2a,2b−d,3d). A residue is valid if gcd(a,d) divides b and B is in the surviving class mod d/gcd(a,d). Here gcd(a,d)=3^min(h,1 or 2), where h counts odd moves. The discarded branch with noncontracting coefficient and value ≥B−5 at B₀ is safe to discard for that word because both differences are nondecreasing in B. For further extensions the smallest possible result after the remaining t moves is bounded below by the hypothetical all-odd inverse, with numerator 2^t a B+2^t(b−d)+3^t d and denominator 3^t d. If even this bound is above the source with coefficient ≥1, all shorter extensions are excluded too: an actual positive shorter result can only be decreased by further applying the all-odd map in real arithmetic. Every admitted contracting word was checked to be below B₀−5 at B₀=2^21, so then it is below n throughout its legal ray. Legal inverse words from positive integers have positive inputs.

```js
function scan(z,p,q,L){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');let r=P[Math.max(0,h-(z===7?1:2))],R=r===1n?0n:((-b/g*inv((a/g)%r,r))%r+r)%r;good.push({l,w,R,r,h});}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}
function value(bank,base){
 let root={};const ins=(v,k)=>{let a=root;for(let i=0;i<k;i++){if(a.hit)return;let d=Number(v%3n);v/=3n;a=a[d]??={};}a.hit=1;};
 for(let {R,r,h,z} of bank) {if(r===1n||R%3n===BigInt(base)){const k=h-(z===7?1:2); if(r===1n){ins(0n,0);continue;}ins((R-BigInt(base))/3n,k-1);}}
 let leaves=[];function rec(a,d,R,r){if(a.hit){leaves.push([R,r,d]);return;}for(let i=0;i<3;i++)if(a[i])rec(a[i],d+1,R+r*i,r*3);}
 rec(root,0,base,3);let n=leaves.reduce((s,[,,d])=>Math.max(s,d),0);let num=leaves.reduce((s,[,,d])=>s+3**(n-d),0);return {num,den:3**n,leaves};
}
const X=scan(7,3n,2n,25).map(o=>({...o,z:7}));
const Y=scan(10,9n,4n,25).map(o=>({...o,z:10}));
const checks=[[20,3305,177147],[21,3357,177147],[22,3357,177147],
 [23,32307,1594323],[24,32575,1594323],[25,32575,1594323]];
for(const [L,n,d] of checks){
 const a=X.filter(o=>o.l<=L), b=Y.filter(o=>o.l<=L);
 const A=value(a,2), B=value(b,2), U=value([...a,...b],2);
 if(U.num!==n||U.den!==d)throw Error("incorrect union "+L);
 let both=[];
 for(const [r,p] of A.leaves)for(const [s,q] of B.leaves)
   if((r-s)%Math.min(p,q)===0)both.push(p>=q?[r,p]:[s,q]);
 if(JSON.stringify(both)!==JSON.stringify(L<23?[]:[[2883974,4782969]]))
   throw Error("incorrect intersection "+L);
}
```

Other cross-archive inputs: [same-address joint table seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/signed-table-joint-seam-law.md) distinguish a shared quotient from a landing; [square observers](https://github.com/eliottcassidy2000/math/blob/91d94f193e609ac420f53ba2aed4c4d0f2cd55e1/research/collatz-pell-one-bit-adaptive-full-clock.md) distinguish a reconstructed modular clock from an integer witness. In the [actual-prime valuation patches](https://github.com/eliottcassidy2000/math/blob/be774ae2274345a4d7fbf07f0d86440c11654a78/research/gilbreath-consecutive-prime-patches-independent-primewise-priority-metrics.md), a fixed prime valuation can likewise mark different named endpoints. Nothing in the present argument bounds prime gaps, demonstrates a cap on the leading wall, or proves universal Collatz descent.
