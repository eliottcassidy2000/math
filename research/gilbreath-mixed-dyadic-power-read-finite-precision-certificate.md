# Three critical pairs for mixed dyadic power reads

A bounded unsigned fold height d is known only by a bank of residues d^e mod 2^B, with arbitrary positive integer exponents e and nonnegative budgets B. The [sharp square-only budget](https://github.com/eliottcassidy2000/math/blob/60fe42bf89d9fddbd181ff8effa60470f79cd2e7/research/gilbreath-bounded-square-only-exact-precision.md) is one coordinate of a joint precision region. There are at most **four explicit height pairs** certifying the entire region for 0≤d≤H, and only three at the standard fence H=2^(k−1)−1. No search over exponents, budgets, or height pairs is necessary.

## Certificate for any height fence

Assume H≥1, put L=floor(log₂ H), R=H−2^L, and always include the pair (0,2^L). For each 0≤v≤L with the required M=floor(H/2^v), let u=floor(log₂(M−1)). Use these further pairs:

* **Sum-dominant:** For the largest v with M≥3, include 2^v(2^u−1, 2^u+1).
* **Difference-dominant:** Among v with M≥5 take the largest v from each nonempty band 2^v≤R and 2^v>R. Include 2^v(1, 2^u+1) for each.

The bank recovers every d exactly iff each listed pair is separated by some read (not necessarily the same read for different pairs). If no exponent-one read is present, keep only the largest v of the difference-dominant witnesses: three pairs suffice at arbitrary H. At H=0 no pair is needed.

**Proof.** On unequal valuations, including comparison with zero, the valuation of the difference of e-th powers is e times the smaller valuation. So (0,2^L) is extremal simultaneously for every exponent, and a read separating it separates every pair of unequal valuations.

For equal valuations, write the two heights as 2^v times distinct positive odd units a,b≤M. Put l=ν₂(a−b), r=ν₂(a+b). Exactly one of l,r is 1. By the 2-adic lifting-the-exponent identity the valuation of the power difference is
\[
 \begin{cases}
 ev+l,& e\ \textrm{odd},\\
 ev+\nu_2(e)-1+l+r,& e\ \textrm{even}.
 \end{cases}
\]
On the difference-dominant branch r=1, the largest l is u, realized by units (1,2^u+1); this branch exists iff M≥5. On the sum-dominant branch l=1, the largest r is u+1, realized by (2^u−1,2^u+1); this branch exists iff M≥3. The sharp upper bound on r follows since two distinct odd units with sum a multiple of 2^r require one at least 2^(r−1)+1. Thus in either branch the displayed pair maximizes every read valuation simultaneously at fixed v.

Now u=L−v when 2^v≤R, and u=L−v−1 otherwise. Within each band, the difference-branch valuations are nondecreasing with v. Across the switch the change in the worst-case valuation is e−2 for both parities, so only e=1 can make that change negative. In the sum branch the odd-exponent valuation ev+1 is nondecreasing throughout, and the even-exponent valuation is also nondecreasing across the switch (e≥2). This removes all but the listed pairs. Necessity needs no relaxation: every retained witness lies inside the original height fence.

## Standard dyadic fence and examples

For k≥4 and H=2^(k−1)−1 the whole certificate is
\[
 (0,2^{k-2}),\qquad
 2^{k-3}(1,3),\qquad
 2^{k-4}(1,5).
\]
At k=3 omit the last pair. One pure even power e needs exactly
\[
 \max\{e(k-2)+1,\ e(k-3)+\nu_2(e)+3\}
\]
digits, giving 2k−2 for e=2. A pure odd power needs e(k−2)+1. For even exponents e≥6 the zero/nonzero pair is already dominant; the high-valuation reflection is the delicate case for e=2 (and ties for e=4).

As an example of combining budgets, at H=15 a square modulo 2^7 and a cube modulo 2^8 **jointly** recover d. The square alone misses (4,12); the cube alone misses (0,8). This resolves the precision question with side information, not the prime-side height bound.

The finite certificate is a valuation-stratified version of the [dyadic two-root precision test](https://github.com/eliottcassidy2000/math/blob/41963b23264fea0af75942cff89fde1cc8463377/research/witt-split-quadratic-exact-residue-field-precision.md), and the unequal/sum/difference trichotomy plays the role of the branch labels in the [mixed-sign Gilbreath observer](https://github.com/eliottcassidy2000/math/blob/de429355dbc624cb43c755764d2bfed225d23113/research/gilbreath-mixed-sign-boundary-probe-exact-small-caps.md). The height is taken as bounded from the outset in both comparisons. No information on the actual leading prime wall is inferred.

## Replay

Compare the certificates to all pairs of heights for every H≤36 and a two-read bank with exponents at most six, varying both precisions. The check includes zero digits and repeated exponents.
~~~js
function certificate(H){
 if(!H)return [];
 const L=Math.floor(Math.log2(H)),P=2**L,R=H-P,out=[[0,P]];
 for(const r of [false,true]){
  // false: difference-dominant; true: sum-dominant.
  const ends=new Map();
  for(let v=0;2**v<=H;v++){
   const M=Math.floor(H/2**v);
   if(M<(r?3:5))continue;
   const band=(2**v<=R?1:0);
   ends.set(band,v);
  }
  for(const v of (r&&ends.size ? [Math.max(...ends.values())] : ends.values())){
   const q=2**v,u=Math.floor(Math.log2(Math.floor(H/q)-1));
   out.push(r?[(2**u-1)*q,(2**u+1)*q]:[q,(2**u+1)*q]);
  }
 }
 return out;
}
function val(a){let v=0;for(;!(a&1n);v++)a>>=1n;return v;}
let checks=0;
for(let H=1;H<=36;H++)for(let e=1;e<=6;e++)for(let f=e;f<=6;f++){
 const heights=Array.from({length:H+1},(_,i)=>[BigInt(i)**BigInt(e),BigInt(i)**BigInt(f)]);
 const order=(a,b)=>[val(heights[b][0]-heights[a][0]),val(heights[b][1]-heights[a][1])];
 const all=[];for(let a=0;a<=H;a++)for(let b=a+1;b<=H;b++)all.push(order(a,b));
 const few=certificate(H).map(([a,b])=>order(a,b));
 for(let N=0;N<=e*6+2;N++)for(let M=0;M<=f*6+2;M++){
  const collision=([a,b])=>a>=N&&b>=M;
  if(all.some(collision)!==few.some(collision))throw Error("precision mismatch");
  checks++;
 }
}
console.log(checks);~~~
