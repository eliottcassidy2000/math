# The odd part is the exact residue-only obstruction

This sharpens the [residue-only popcount obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/e6308f314d136a394895f81aa3a825941e328a3b/abstract-concepts/gilbreath-residue-only-origin-popcount-obstruction.md), in the same model: forward expansion of a marked origin interval charges the largest modular lower floor of a crossed rib, over runs containing that origin; integer sibling heights and actual larger-parent comparisons are not used.

Let the origin height be g=2^a u, u odd. For any positive tape and any left-wall target reachable from the origin, the cheapest relaxed path pays at most

    g − (u+1)/2.

Moreover this is the exact maximum over unrestricted positive tapes and marked left-wall targets: a symmetric tape attains it for every g. Thus an odd origin g retains at least (g+1)/2 in this relaxation, rather than only its binary population count. For g=45 this leaves 23 instead of 4. Equality of the obstruction in the abstract tape does not assert the availability of such a tape on actual primes.

## Compress each boundary with its *next* gcd

Follow the path expanding left first. As in the atlas card this exits each eligible marked run at its left endpoint, and charges only at strict gcd drops. Let c be the gcd just before including such a boundary gap x, and d=gcd(c,x) just afterward. Every relevant modulus divides c, so its floor at x is at most dist(x,cZ). With q=c/d and x=d z, one has gcd(z,q)=1. Thus this step costs at most

    d · max_(gcd(z,q)=1) dist(z,qZ) ≤ d floor(q/2).

The maximizing circular distance on the reduced classes is (q−1)/2 for odd q, 1 for q=2, q/2−1 if 4 divides q, and q/2−2 for q≡2 mod 4 with q>2. This follows by taking the first coprime integer at or below q/2; the stated candidates have gcd 1. We only need the bound floor(q/2).

Let F(c)=c−(oddpart(c)+1)/2. If q is odd, write v=oddpart(d); then F(c)−F(d)=(q−1)(d−v/2)≥d(q−1)/2. If q is even, write q=2^j w with w odd. Now F(c)−F(d)=d(q−1)−v(w−1)/2≥dq/2 using v≤d and q−1≥w. Thus every charge is at most the drop in F. It telescopes to at most F(g), as F is nonnegative. Equality in this potential bound permits an even quotient only if q=2, and an odd quotient only after d is odd, with the gap's reduced residue attaining the maximal circular distance. This explains why the powers of two must be stripped first at a maximizing chain.

## Simultaneous sharpness

Factor the origin by stripping all factors 2 first, then the odd prime factors in any order: c₀=g, c_i=c_(i−1)/p_i, ending with 1. Put a symmetric pair of gaps x_i=c_i floor(p_i/2) at distance i from the center g. For each i the gaps strictly inside that pair have gcd c_(i−1), and the pair is not divisible by c_(i−1). So the pair bounds a run of modulus c_(i−1), with common floor x_i. Choose the left-wall apex of the entire symmetric word as target. Any path from the center exits every one of those nested runs, and each exit uses a different step (only one endpoint expands at each step and the boundaries are distinct on that side). Hence the cheapest path pays at least the sum of the x_i. The 2-steps sum to g−u, and the odd steps sum to (u−1)/2, for total F(g). The generic upper bound gives the opposite inequality.

This refinement cannot close a real wall proof. It pinpoints which extra information has to be nonmodular even when the ordered relaxation is implemented exactly.

## Divisor replay

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
const M=1024, C=[0], r=[0], best=[0,0];
for(let q=1;q<=M;q++){
 r[q]=0;
 for(let j=1;j<q;j++)if(gcd(j,q)===1)r[q]=Math.max(r[q],Math.min(j,q-j));
}
for(let g=2;g<=M;g++){
 let v=0;
 for(let d=1;d<g;d++)if(g%d===0)v=Math.max(v,d*r[g/d]+best[d]);
 best[g]=v;
 let u=g;while(u%2===0)u/=2;
 if(v!==g-(u+1)/2)throw Error([g,v,u]);
}
console.log([best[7],best[12],best[45],M]);
```
