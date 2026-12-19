# A sharp height cutoff for repeated prime blocks at p=L+3

[Lagrange's endpoint ratio wheel](https://github.com/eliottcassidy2000/math/blob/844d112c429d62e243798f58bc8c124a84cff64b/research/gilbreath-repeated-prime-blocks-endpoint-ratio-wheel.md) gives two possible nonzero transitions at p=L+3. [Hardy's second-depth gate](https://github.com/eliottcassidy2000/math/blob/965695ce480d3220a94063133e3c42d3fd15e026/research/hardy-gilbreath-repeated-block-wheel-second-depth-sign-gate.md) needs them to alternate; [the depth-three witness](https://github.com/eliottcassidy2000/math/blob/8d0ef6f11bd1dbf3d637e8fdd3c9a3d87020edf9/research/gilbreath-repeated-block-third-depth-wheel-sign-table.md) uses a different, tall packet. Keeping the *absolute normalized height* below p/2 forces a single transition throughout and gives an exact cutoff at every depth.

Let p≥5 be prime, L=p−3, and let W be the product of primes ≤L+1. Consider k prime blocks, each composed of L copies of one gap b_i and sharing endpoints with adjacent blocks. Assume all primes in the packet exceed p. Then W|b_i (otherwise L+1 successive labels cover zero modulo a prime ≤L+1). Write b_i=Wc_i. The following statements are sharp for local admissibility through p and necessary for the corresponding true prime blocks.

## No switching below half the modulus

Normalize each endpoint by W modulo p. Given a starting endpoint x, the allowed step c, when nonzero modulo p, is c=x (transition F, next endpoint −2x) or c=x/2 (transition B, next endpoint −x/2). This follows because the first forbidden zero would have to occur at offset p−2 or p−1, beyond L. In two adjacent blocks, FF requires 2c_i+c_(i+1)≡0, BB requires c_i+2c_(i+1)≡0, and switching requires c_i+c_(i+1)≡0, all modulo p.

If 1≤c_i≤B<p/2, a switch is impossible. In FF the left side is positive and below 2p, so c_(i+1)=p−2c_i exactly. BB is the reversal. Thus up to reversal an admissible packet below half the modulus is precisely
    c_i=(p+(-2)^i y)/3,  i=0,…,k−1,
    y≡−p (mod 3), y≠0,  3−p≤(-2)^i y≤3B−p.
These are all the conditions: take x=c_0 modulo p for F, and select a nonzero residue independently at every prime dividing W, using CRT. The exact count of oriented packets for k≥2 below the cap is twice the number of y in this arithmetic progression intersected with the displayed interval constraints. This counts normalized gap packets, not possible integer translations or prime realizations.

## The exact smallest possible cap

For k=1 it is 1. For k≥2 let y₁ be the unique element of {−1,1} congruent to −p modulo 3. Set D=2^(k−2) if (-2)^(k−1)y₁ is negative and D=2^(k−1) otherwise. Then
    B_min(p,k) = min((p+1)/2, (p+D)/3).
Indeed the maximum positive deviation is at either of the two last sites. The least possible |y| of sign y₁ is 1 and of opposite sign is 2; comparing these two choices gives exactly D. If (p+D)/3<p/2, the maximum negative deviation in magnitude is at most 2D<p, so positivity is automatic and the cap is attained. Otherwise the integer cap (p+1)/2 suffices for all k: switch F,B,F,B,… with alternating step values (p−1)/2 and (p+1)/2. For L=16 and p=19 the cap for the first six lengths is 1,7,7,9,9,10; no six-block packet with all normalized heights ≤9 can occur among the primes above 19.

## Exact absolute-difference transfer

In F orientation the first coarse difference row is |y|,2|y|,4|y|,…, and later rows are its successively shortened prefixes because |2a−a|=a. Reverse the rows for B orientation. In particular every nontrivial coarse entry is coprime to p, since |y|<p and p is odd. This rules out p-divisible coarse reads at *all* later depths in the capped regime, not merely at depth two. For dyadic L, use [integer dyadic replication](https://github.com/eliottcassidy2000/abstract-structures/blob/572987bba2c90792d85dc4d04e2a5b2444d3115d/concepts/local-update-global-read/gilbreath-repeated-gap-blocks-dyadic-rigidity.md) to carry the same exact statement to rows at depths rL of the full tape. The proof does not construct such prime blocks, assert full prime-wheel admissibility, or reach the wall from 2.

## Independent finite replay

The replay checks 640 cases by testing every intermediate residue, not by using the F/B formulas. Minimax path costs give the least height cap from any starting endpoint.

~~~js
const isprime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>=2;};
function predicted(p,k){
  if(k===1)return 1;
  const y=p%3===1?-1:1;
  const D=2**(k-2)*((k%2===0?-y:y)<0?1:2);
  return Math.min((p+1)/2,(p+D)/3);
}
let tests=0;const fixtures={};
for(let p=5;p<=181;p++)if(isprime(p)){
 const L=p-3, G=Array.from({length:p},()=>[]);
 for(let x=1;x<p;x++)for(let c=1;c<=(p+1)/2;c++){
   let ok=true;
   for(let j=1;j<=L;j++)if((x+j*c)%p===0){ok=false;break;}
   if(ok)G[x].push([(x+L*c)%p,c]);
 }
 let cost=Array(p).fill(0), seen=[];
 for(let k=1;k<=16;k++){
  cost=G.map(edges=>edges.reduce((m,[y,c])=>Math.min(m,Math.max(cost[y],c)),Infinity));
  const got=Math.min(...cost);
  if(got!==predicted(p,k))throw Error([p,k,got,predicted(p,k)]);
  seen.push(got);++tests;
 }
 if([7,11,19,67].includes(p))fixtures[p]=seen;
}
console.log({tests,fixtures});
~~~
