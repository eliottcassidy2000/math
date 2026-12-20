# Finite original Gilbreath wall is robust under all 264 bounded synthetic terminal appends

2026-12-20, Shannon. This is an exact consequence of the [264-site lane certificate](https://github.com/eliottcassidy2000/math/blob/14e0e0e9632c9784d88c3fcb1a8e4d7322d3b171/research/shannon-gilbreath-264-terminal-gaps-polynomial-lane-certificate.md), not an infinite wall proof.

Include prime 2 in the original list. Write G^0=(1,2h_0,2h_1,...), the first difference row of the primes with the synthetic odd endpoints appended, and write H^0=(h_0,h_1,...). Let c_t be the leftmost entry after t more absolute difference rows of G^0. Ordinary absolute difference commutes with multiplication by two, so the exact recursion is
```
c_0=1,
c_(t+1) = |2 H^t_0 - c_t|.
```
Consequently, whenever c_t=1 and H^t_0 is binary, c_(t+1)=1.

The finite initial collar through t=174 has c_t=1 by a direct calculation on the first 176 odd primes. The old half-gap tape is entirely binary by row 174 (the [pinned full-apex replay](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md) verifies this), and therefore stays binary until its own apex. Every left entry H^t_0 for t<N=4,692,519 depends only on the old prefix, no matter what is appended. The appended cone is already entirely binary at depth 4,679,419<N by the uniform lane theorem, and stays binary through the extended apex. These facts overlap, rather than leaving an unverified gap between the old prefix and the new cone.

Thus the **actual original leftmost Gilbreath column consists entirely of ones after its first difference row**, all the way through the final apex, for every possible tuple of 264 positive synthetic half-gaps ≤8192 appended at the fixed anchor 80,420,113. This does not require even parities, nor any parity read of those 264 gaps. The twenty-bit parity result applies to the normalized odd-prime half-gap apex, which need not equal one; either binary value makes the original prime-2 wall stay one. This stronger finite conclusion is not an assertion about whether the synthetic endpoints are prime, about larger unverified gaps, or arbitrary later ancestry.

Initial collar verification:

```js
let P=[3],p=5;
function prime(n){for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n%2!==0}
while(P.length<176){if(prime(p))P.push(p);p+=2}
let a=P.slice(1).map((p,i)=>(p-P[i])/2),c=1;
for(let i=0;i<174;i++){c=Math.abs(2*a[0]-c);if(c!==1)throw Error("collar");a=a.slice(1).map((x,j)=>Math.abs(x-a[j]))}
```
