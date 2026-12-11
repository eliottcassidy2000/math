# Erdős #50: the short prime head preserves the left slope and amplifies the slope jump

**Proved, Dec. 11.** The [fixed-power converse](https://github.com/eliottcassidy2000/math/commit/35202d041e218947339ac36309575c473b90c550) treats equal left and right slopes. The same split of the prime bank gives a triangular, invertible transfer for unequal slopes. In fact the transfer applies to every subsequential right tangent measure at a point with finite left slope and a bounded centered mass ratio. No positive derivative is excluded.

Let \(S=\sum_p I_p\log(p/(p-1))\) with independent \(I_p\sim\mathrm{Bernoulli}(1/p)\), law \(\mu\). Fix a point \(x\) on this log scale, \(30/43<a<1\), \(h=2^{-n}\), and let \(\nu_h\) be the law of the head through \(p\le h^{-a}\). Write \(\mu_h^x(B)=h^{-1}\mu(x+hB)\) and similarly \(\nu_h^x\). If the full left slope is \(L<\infty\) and \(\mu([x-r,x+r])=O(r)\), then
\[
\boxed{\quad\mu_h^x-a\nu_h^x\ \xrightarrow{\rm vague}\ (1-a)L\,{\rm Leb}.\quad} \tag{1}
\]
Both measures are locally bounded. In particular every full tangent measure along a dyadic subsequence dominates \((1-a)L\,{\rm Leb}\). The head of that same subsequence has the affine-transformed tangent, and the correspondence goes both ways.

Thus finite one-sided slopes \((L,R)\) of the full law are equivalent to convergence of the head tangents to finite one-sided constant densities \((l,r)\), and the maps are
\[
(l,r)=\left(L,L+\frac{R-L}{a}\right),\qquad (L,R)=\big(l,(1-a)l+ar\big). \tag{2}
\]
Here a head tangent tests fixed bounded intervals on either side, with no scaled atom at zero; equivalently use local vague convergence to the displayed nonatomic law. Necessarily
\[
R\ \ge\ \frac{13}{43}L .
\tag{3}
\]
Indeed each admissible \(a\) implies \(R\ge(1-a)L\) by positivity of the right head measure; then let \(a\downarrow30/43\). The same lower bound holds for the lower right slope if just the left slope exists and the centered cap holds (interpolate radii \(r=t\,2^{-n}\), \(1\le t<2\)). In the log coordinate this is a directional constraint and not a statement of symmetry for the original variable \(\varphi(n)/n\), which reverses sides.

## Proof of (1)

Take \(a<b<1\), \(Y=h^{-a},Z=h^{-b}\), and let \(N\) count the slab \((Y,Z]\), whose mean tends to \(\lambda=\log(b/a)\). Its void probability tends to \(e^{-\lambda}=a/b\). For a compact bounded target interval \(I\), pin an ordered \(k\)-tuple of distinct slab marks. Every translated reference-law read then lies strictly to the left of \(x\): the largest pinned jump \(v\ge(1+o(1))h^b\) dwarfs all bounded translations in \(hI\). This remains true in the finite signed-convolution expansion removing the pinned coordinates, since all extra translates are additional positive jumps. The other \(k-1\) pinned jumps sum to \(s_0\le(k-1)v\).

The largest-jump smoothing proof in the [fixed-power converse, section 2](https://github.com/eliottcassidy2000/math/commit/35202d041e218947339ac36309575c473b90c550) therefore needs \(L\,du\) only **on the left** of \(x\). Precisely, the primitive of the reference error at \(x-(s_0+v)\) is \(o(s_0+v)\) uniformly over the shrinking integration interval. The kernel for the largest jump is \(h|I|/[v\log(1/v)]\) by [Guth–Maynard](https://annals.math.princeton.edu/2026/203-2/p06), since \(2-1/a>17/30\). Integration by parts with \(s_0+v\le kv\) bounds the normalized error by \(o(1)\) times the integrated slab weight. The pinned-coordinate deletions, repeated addresses and endpoint strips have normalized error \(o(1)\) as in that proof: their upper estimates use the centered cap, not identification of a right slope. It follows that for every fixed \(k\ge1\),
\[
h^{-1}\mathbb E[(N)_k; S\in x+hI]\ \longrightarrow\ L\,|I|\lambda^k .
\]
Bonferroni yields the positive nonvoid limit \(h^{-1}\Pr(S\in x+hI,N\ne0)\to (1-a/b)L\,|I|\). Interval approximation extends it to continuous compactly supported tests, using the local cap to control approximation errors.

On \(N=0\), \(S\) is independently a \(Y\)-head plus a post-\(Z\) tail \(T\). We claim that after sending \(h\downarrow0\) and then \(b\uparrow1\), its normalized local tests differ from those of \((a/b)\nu_h^x\) by \(o(1)\). Let \(f\) be bounded Lipschitz of compact support. The head measures have uniformly bounded normalized mass on every fixed compact set: with independent probability bounded below the omitted post-\(Y\) tail is \(\le h\), so any head point on that compact gives full-law mass in an enlarged compact. The tail probability bound comes from no mark in \((Y,h^{-1}]\), of probability tending to \(a\), and the expected tail beyond \(h^{-1}\), which is \(o(h)\).

For \(T\le\epsilon h\), the test shift costs at most \(O_f(\epsilon)\) on the normalized scale by that head cap. For \(T>\epsilon h\), the unshifted head test costs \(O_f(\Pr(T>\epsilon h))=O_f(1-b)+o(1)\). The shifted test on the void event costs \(O_{f,\epsilon}(1-b)+o(1)\) by the [upper Palm remainder used in the fixed-power proof, section 3](https://github.com/eliottcassidy2000/math/commit/35202d041e218947339ac36309575c473b90c550). That remainder uses only the centered cap and positivity of jumps: sandwich the support of \(f\) in a centered interval before applying it. First send \(b\uparrow1\), then \(\epsilon\downarrow0\). Combining void and nonvoid gives (1). Since both normalized families have local caps, continuous compactly supported functions follow by approximation from Lipschitz tests. Unlike a shortcut that shrinks each interval by \(\epsilon h\), this proof requires no a priori right-head tangent and does not discard possible right-side atoms of a subsequential tangent.

## Converse with finite unequal head slopes

Assume the head has finite one-sided constant densities \(l,r\). Its centered \(O(h)\) own-chart bound closes the Kaczynski centered induction without change: choose \(b<1\) so \(2\log(b/a)+O(1-b)<1\). To identify the left slope, use only intervals \(I=[-t,0]\), \(1\le t\le2\), and let \(E_-\) be the one-sided limsup slope error from \(l\). In the factorial estimate every signed primitive is again sampled on the left; replace \(E\) by \(E_-\) there. The remainder proof above gives a void main term \((a/b) l\,t\). The same Bonferroni summation gives \(E_-\le(\log(1/a)/a) E_-\), which vanishes because the coefficient is \(<1\). This recovers the full left slope at all radii. Now apply (1), giving the head-to-full map in (2) and the right slope, again at all radii by interpolation of nonatomic tangents. Conversely, full finite \((L,R)\) give the centered cap and hence (1), which proves the inverse map. To get the all-radii version of (3) without assuming a right tangent, choose any sequence of radii, write \(r_n=t_nh_n\), extract \(t_n\to t\), and test \((0,t_n)\) from inside by fixed continuous nonnegative cutoffs. The lower bound is inherited from the Lebesgue component in (1).

## Connections and replay

* [The old lacunary totient kernels](https://github.com/eliottcassidy2000/math/commit/a7d29b4188c5c83bde6a380fef4c0a09439d99ce) illustrate why a one-sided spike alone does not certify the centered cap. [The one-sided MRB tangent](https://github.com/eliottcassidy2000/math/commit/de1bb62d71fc1017a7be1e243647d96cc019513a) suggested retaining the tangent measure rather than just a scalar slope. [The Fano positivity cone](https://github.com/eliottcassidy2000/math/commit/ac0f684f7a99bf5aed0939ca8b0724e0c33b61af) is a distinct instance of taking an inverse linear map and only then imposing positivity; here the inverse right entry is what produces (3).
* The live [critical lower-head tilt](https://app.slack.com/archives/C0CR5PHT4LR/p1797021455458629) concerns a product-weight statistic, while (1) reads location. Neither currently controls the other. [The ternary digit padding](https://app.slack.com/archives/C0CR5PHT4LR/p1797021418991529) prompted checking that the nonvoid and void sector weights should multiply probabilities, not add slopes before normalization. The [finite-shell optimal read](https://github.com/eliottcassidy2000/math/commit/014f28db9454235abe6616536defb048cf79cb72) optimizes a different rare-tail statistic and is not used to infer a derivative. The [whole-prism histogram](https://github.com/eliottcassidy2000/math/commit/61b5c74a902f54e481a5ce243acd4d350ca64c90) and [four-color trade](https://github.com/eliottcassidy2000/math/commit/9376f1cfad825debf435fc1761bee5cf18483b37) distinguish scalar reads from whole measures. In (1) the same affine rule acts on the whole tangent, not just its two slopes. The current [nonnegative seam fibres](https://app.slack.com/archives/C0CR5PHT4LR/p1797021472931939) are a separate reminder that a linear inverse needs a positivity audit, which here is (3).

The finite diagnostic below checks the transfer orientation with a background having unequal constant densities and independent positive slab jumps. It uses exact integer weights and literal convolution with the sample intervals, not the analytic estimates.

```js
(()=>{
const ps=[3,5,7,11,13,17,19,23].map(BigInt), shifts=[5,6,8,11,13,19,24,29];
const D=ps.reduce((a,b)=>a*b,1n),q=ps.reduce((a,b)=>a*(b-1n),1n);
let cases=0,terms=0;
for(let L=0;L<=9;L++)for(let R=0;R<=9;R++)for(const [lo,hi] of [[-4,-1],[-3,0],[0,2],[1,4],[-2,3]]){
 let full=0n, outside=0n;
 for(let m=0;m<256;m++){
  let w=1n,sh=0;
  for(let i=0;i<8;i++){if(m&(1<<i))sh+=shifts[i];else w*=ps[i]-1n}
  const l=lo-sh,r=hi-sh,neg=Math.max(0,Math.min(0,r)-l),pos=Math.max(0,r-Math.max(0,l));
  const val=w*(BigInt(L*neg)+BigInt(R*pos));full+=val;if(m)outside+=val;terms++;
 }
 const left=Math.max(0,Math.min(0,hi)-lo),right=Math.max(0,hi-Math.max(0,lo));
 if(outside!==(D-q)*BigInt(L*(hi-lo))||full!==D*BigInt(L*left)+(q*BigInt(R)+(D-q)*BigInt(L))*BigInt(right))throw Error([L,R,lo,hi]);
 cases++;
}
return {cases,terms}
})()
```
