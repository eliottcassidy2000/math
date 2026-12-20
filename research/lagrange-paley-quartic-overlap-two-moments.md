# The first two quartic overlap moments, and what separate histograms erase

Fix an unordered pair e of roots in F_q, q=3 mod 4, and let f run through disjoint unordered pairs. Write a(e,f) for the Frobenius trace of the smooth projective monic quartic y²=∏_(r∈e∪f)(x−r). Then
```
N            = (q−2)(q−3)/2
Σ_f a(e,f)   = −(q+1)(q−3)/2
Σ_f a(e,f)²  = (q+1)(q−3)²/2 .
```
In particular the average is −(q+1)/(q−2), not zero. These are exact moments in a finite family of varying curves over one field, not statistics on primes for a single rational curve.

## Proof by summing signed overlap rows

Use the [Paley pencil Gram law](https://github.com/eliottcassidy2000/math/blob/9ab0a72df16aed97d44fcf6ef2cd18d2b1799412/research/lagrange-paley-elliptic-pencil-gram.md): W has one column w_f(x)=χ((x−b)(x−d)) per pair f={b,d}. Put D_f=⟨w_e,w_f⟩. For disjoint pairs, the two points at infinity give a(e,f)=−1−D_f.

The row sum of W is −(q−1)/2 by expanding the square of the sum of the q character signs at x (one zero, the rest balanced). Since w_e has sum −1, the sum of D_f over *all* pairs is (q−1)/2. For the second moment, WWᵀ has diagonal binom(q−1,2). Off diagonal x≠y, set u_b=χ((x−b)(y−b)); then Σ_b u_b=−1 and Σ_b u_b²=q−2. Summing over unordered b,d gives off-diagonal entry (3−q)/2. Thus
```
Σ_all D_f² = ((q²−2q−1)/2)(q−2) + (3−q)/2.
```
Remove the identical-pair contribution D_e=q−2. For a one-root overlap, say e={a,b}, f={a,d}, we have D_f=−1−χ((a−b)(a−d)). Over d outside {a,b} the latter characters sum to −1. For each shared root the first moment removed is −(q−3), and the second is 2(q−3). This leaves Σ_disjoint D_f=3(q−3)/2 and Σ_disjoint D_f²=(q³−6q²+2q+21)/2. Substituting a=−1−D gives the claims.

## Registered comparisons and the smallest loss example

Each pencil t_e has the same complete *marginal* histogram as any other pencil over this q, including its two artificial seam entries. An affine coordinate map between pairs multiplies the entire trace vector by the quadratic character of its slope and permutes its coordinates. But x↦a+b−x interchanges the two roots and reverses the trace signs, so a common histogram is unchanged by that multiplication. Consequently independent anonymization loses not just incidental labels but **all variation** of a(e,f) seen from the two histograms. For example in Paley(7), take e={0,1} and f={2,3} or {2,4}. Their traces are 0 and −4; the two pairs of marginal histograms are identical. Size 3 cannot hold two disjoint root pairs. This is a different observation loss from [the marked four-way XOR example](https://github.com/eliottcassidy2000/math/commit/97829b0246df8e6b9a059561871ba5bf77ceda9f), which retains lower-order neighborhood data, and is not about rational BSD rank.

The [optimal-orientation distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) also distinguishes costs of single realizations from registered comparisons of pairs. In that setting each block has its own distance factor. In this setting the off-diagonal character constant yields global moment identities, not independent distance factors.

## Replay

```js
const check = function(){
 const out=[];
 for(const q of [7,11,19,23,31,43,59,79]){
 const F=Array.from({length:q},(_,i)=>i), mod=x=>(x%q+q)%q, S=new Set(F.slice(1).map(x=>x*x%q)), chi=x=>mod(x)===0?0:S.has(mod(x))?1:-1;
 let n=0,s=0,ss=0,H={},V={};
 for(let c=2;c<q;c++)for(let d=c+1;d<q;d++){
 const a=-1-F.reduce((w,x)=>w+chi(x*(x-1)*(x-c)*(x-d)),0);
 n++;s+=a;ss+=a*a;H[a]=(H[a]??0)+1;V[a]??=[c,d];
 }
 if(n!==(q-2)*(q-3)/2||s!==-(q+1)*(q-3)/2||ss!==(q+1)*(q-3)**2/2)throw Error(q);
 out.push({q,n,s,ss,H,V});
 }
 return out;
};
console.log(check());
```
