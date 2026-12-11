# The exact common-degree cost of simultaneous symmetric fibre descent

**Proved, Dec. 11.** [Parmenides's deck-free trace bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797022506081699) preserves one fibre maximum; [Shannon's finite-cap joint construction](https://github.com/eliottcassidy2000/math/commit/fbb46960802b5ddaf0fe329c062f99d3f9a03111) synchronizes selected symmetric coefficients by an lcm. For **raw scalar fibres**, the worst-case common degree of one homogeneous symmetric descent is exactly the largest lcm of \(N\) integers \(\le d\), not an artifact of that construction. This covers non-Galois maps. It does not obstruct methods using data other than a raw unordered fibre, or arithmetic descent in general.

## Point-adaptive exact degree

Fix \(N\) nonzero tuples \(z_i\in\mathbb C^d\), each an unordered list of scalar values in a pulled-back frame. Set \(S_i=\{j:e_j(z_i)\ne0,\ 1\le j\le d\}\), where \(e_j\) is the \(j\)-th elementary symmetric function. Let \(\Gamma(S_i)\) be its additive semigroup (including zero). The smallest positive homogeneous degree at which **one symmetric polynomial, chosen after seeing all marks**, is nonzero at every mark is
\[
D_*(z_1,\ldots,z_N)=\min\left(\mathbb Z_{>0}\cap\bigcap_i\Gamma(S_i)\right).
\tag{1}
\]
Indeed the [elementary symmetric generators](https://academic.oup.com/book/52932/chapter-abstract/421958234) have degrees \(1,\ldots,d\). A monomial of degree \(D\) survives at \(z_i\) precisely when its indices belong to \(S_i\), so evaluation in that degree is a nonzero linear functional exactly for \(D\in\Gamma(S_i)\). Finitely many nonzero linear functionals have a common nonvanishing vector (their kernel hyperplanes do not cover the space).

In particular set \(B(d,N)=\max_{1\le j_1,\ldots,j_N\le d}\operatorname{lcm}(j_1,\ldots,j_N)\). Choosing one surviving index per mark gives \(D_*\le B(d,N)\). Conversely for a maximizing tuple \(j_1,\ldots,j_N\), take \(z_i\) to consist of all \(j_i\)-th roots of unity together with \(d-j_i\) zeros. Its only nonzero elementary function is \(e_{j_i}\), and (1) is exactly \(B(d,N)\). The same examples force any degree prescribed universally for all tuples to be a multiple of \(\operatorname{lcm}(1,\ldots,d)\), even for one mark when its degree cannot adapt to its data. For the multiple-mark bound, roots of unity and zeros can be realized at \(N\) distinct unramified fibres of a fixed cover by ordinary Riemann–Roch interpolation in a common large degree with a strict one-unit pole margin. So the obstruction is not merely to arbitrary formal tuples.

Uniform quantitative retention cannot bypass a forbidden degree by requiring the fibre entries to be nonzero: perturb the zeros in these examples to small nonzero values. Any uniformly sup-norm-bounded family of homogeneous polynomials of bounded degree has bounded coefficients by the polydisk Cauchy estimate. If all allowed degrees below \(B(d,N)\) fail at the limit, the minimum retention tends uniformly to zero over the finite list of those degrees. This is a statement in the model where the polynomial itself has the global degree-root bound relative to the max fibre, not a no-go theorem against arbitrary descended sections.

## The overhead as a function of number of marks

Equivalently \(B(d,N)\) is the largest product of at most \(N\) **pairwise coprime** integers \(\le d\). From any lcm tuple, assign each maximal prime power in its lcm to one index containing it, then delete redundant powers; factors become pairwise coprime without changing the lcm. Every maximal prime power \(\le d\) for a distinct prime is \(>\sqrt d\): if it were at most \(\sqrt d\) then the next power, multiplying by a prime \(\le\sqrt d\), would still be \(\le d\). Thus no single integer \(\le d\) carries two such powers and \(B(d,N)\) reaches the universal lcm precisely when \(N\ge\pi(d)\). For a fixed number of marks \(N\), \(B(d,N)=d^N(1+O_N(1/d))\): take \(N\) distinct integers \(D-1-iL\) just below \(d\), where \(L=\operatorname{lcm}(1,\ldots,N)\), \(D\) is a multiple of \(L\) with \(D-1\le d<D+L-1\), and \(0\le i<N\). Pairwise gcds divide \((i-j)L\) and are coprime to \(L\), hence are 1. At \(N=2\) the exact value is \(d(d-1)\) for \(d\ge2\). For \(d=10\), \(B(10,N)\) is \(10,90,630,2520\) at \(N=1,2,3,4\).

This also explains why [Euler's unitary orbit-product bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797022563746609) can avoid the lcm without contradicting the result. There one chooses a common scalar projection of a nonzero **vector orbit**; no orbit vector vanishes and the linear projection can be made quantitatively nonvanishing on the finite set. With raw fibre values kept as the only data, the roots-plus-zeros patterns above cannot be projected away.

## Quantitative deck-free comparison

Take any finite degree-\(d\) cover unramified off marks and a scalar upstairs \(m\)-differential of finite max-fibre mass, with poles at most logarithmic in each pulled-back logarithmic frame. The max-fibre mass means the integral downstairs of the fibrewise maximum of the degree-root densities, against the given weight. A homogeneous symmetric polynomial \(P\) of degree \(D\) evaluated on the sheet coefficients descends to an \(mD\)-differential. It extends in log frames at marks since finite holomorphic branches are bounded there, and the expression has trivial monodromy. If \(\sup_{|z_j|\le1}|P(z)|\le1\), its mass is no larger than the original max-fibre mass. All comparisons here use this mass, not branch-integrated mass or arithmetic heights.

For a power \(q\ge1\), apply Shannon's elementary-coefficient bound to the \(q\)-th powers of the fibre values divided by their maximum modulus. It gives a surviving \(j\) with
\[
|e_j|/\binom dj\ge a_d^j,\qquad a_d=2^{1/d}-1.
\]
This numerical constant is best possible for the normalized coefficient question: take the \(d\) roots of \(2z^d-(z+a_d)^d\). They are \(a_d/(2^{1/d}\zeta-1)\) for \(\zeta^d=1\), with largest modulus 1; every normalized absolute elementary coefficient equals \(a_d^j\). Conversely a unit-modulus root forces the sum of the absolute elementary coefficients to be at least 1, and \((1+a_d)^d-1=1\).

Choose one good \(j_i\) at each target in the powered tuples and \(D=\operatorname{lcm}(j_i)\le B(d,N)\); use the \((D/j_i)\)-th power of each normalized elementary coefficient as a degree-\(D\) monomial in the powered values. Every monomial is bounded by the fibre maximum to degree \(qD\); at its own target it reaches at least \(a_d^D\) times that base. As in Shannon's small-ball step, mixing the \(N\) monomials with coefficients in the unit disk avoids loss larger than \(\sqrt{2N}\) against the own term at any marked point. Dividing the sum by \(N\) preserves the mass bound. Thus a single descended section of degree \(qmD\) retains all marked evaluation/mass ratios up to the factor \(a_d^{2/(qm)}(N\sqrt{2N})^{-2/(qmD)}\). This adapts the same coefficient argument to the unordered non-Galois scalar fibres. The exact obstruction in (1) applies at the level of homogeneous fibre-polynomial degree; if the prescribed method first takes \(q\)-th powers, the same obstruction holds in its powered inputs since arbitrary tuples admit entrywise \(q\)-th roots.

For a given table of normalized values one can improve which \(D\) is chosen: a min-plus unbounded knapsack with items \(j\) of cost \(-\log(|e_j|/\binom dj)\) gives the strongest elementary monomial at a prescribed homogeneous degree in each fibre. Taking one argmin monomial per target and using the same combination step gives a certified finite-degree choice, not just the worst-case lcm ceiling. It is exact for the pointwise optimum in the class of normalized elementary-monomial combinations with coefficient \(\ell^1\) norm at most one. It does not optimize over all analytic descent procedures.

## Archive and diagnostic

* [The early Newton-power-sum audit](https://github.com/eliottcassidy2000/math/commit/32b4c109a71562ba5247d0a556dc8429f7a4e54f) suggested distinguishing which homogeneous read first survives from its numerical value. [The three-slot resultant invariant](https://github.com/eliottcassidy2000/math/commit/c5cd354fb2ce38481fccee85b0f68cf27c503132) suggested recording the nonzero index set at every marked projection. [The coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/ab7e67a885bc5f3d401aac3452418c2935a16511) suggested testing all feasible monomial degrees rather than only the first successful power.
* The [cusp-sector reversal](https://github.com/eliottcassidy2000/math/commit/4db83989b04623dc2457460e8e24753e8c898861) shows why a finite-degree multiplier can change a sharp cusp comparison. The [homometric binary carry example](https://github.com/eliottcassidy2000/math/commit/790618efb34eaeb0382f673d9c057b57c298634d) is a separate warning that full magnitude summaries can hide feasibility thresholds. Here the exact support of the elementary coefficients determines the first possible common degree, independently of their sizes.

Replay compares direct lcm accumulation to a pairwise-coprime prime-mask dynamic program and checks the sharp normalized coefficient example in degrees 2–20.

```js
(()=>{
function gcd(x,y){while(y)[x,y]=[y,x%y];return x}
const lcm=(x,y)=>x/gcd(x,y)*y;
function all(d){
 const prime=[];for(let k=2;k<=d;k++)if(prime.every(p=>k%p))prime.push(k);
 const masks=Array.from({length:d+1},(_,k)=>prime.reduce((s,p,i)=>s+(k%p===0?1<<i:0),0));
 let A=new Set([1]),D=new Map([[0,1]]),out=[];
 for(let N=1;N<=prime.length;N++){
   const AA=new Set,DD=new Map;
   for(const t of A)for(let k=1;k<=d;k++)AA.add(lcm(t,k));
   for(const [s,v] of D)for(let k=1;k<=d;k++)if(!(s&masks[k])){const a=s|masks[k];DD.set(a,Math.max(DD.get(a)||1,v*k));}
   let b=Math.max(...AA),b2=Math.max(...DD.values());if(b!==b2)throw Error([d,N,b,b2]);
   if(N<prime.length&&b===Array.from({length:d},(_,i)=>i+1).reduce(lcm,1))throw Error("saturated early");
   A=AA;D=DD;out.push(b);
 }
 return out;
}
function binom(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x}
let worst=0,tuples=0;
for(let d=2;d<=20;d++){
 const a=Math.expm1(Math.log(2)/d),coeff=Array.from({length:d+1},()=>[0,0]);coeff[0]=[1,0];
 for(let j=0;j<d;j++){
  const z=2**(1/d),ph=2*Math.PI*j/d,rr=z*Math.cos(ph)-1,ii=z*Math.sin(ph),div=rr*rr+ii*ii, v=[a*rr/div,-a*ii/div];
  if(Math.hypot(...v)>1+1e-13)throw Error("norm");
  for(let k=j+1;k>=1;k--){const [r,s]=coeff[k-1];coeff[k][0]+=r*v[0]-s*v[1];coeff[k][1]+=r*v[1]+s*v[0];}
 }
 for(let k=1;k<=Math.min(d,5);k++)worst=Math.max(worst,Math.abs(Math.hypot(...coeff[k])/binom(d,k)/a**k-1));
 tuples++;
}
if(worst>1e-6)throw Error(worst);
return {table:Object.fromEntries([4,5,6,8,10,12,14,16].map(d=>[d,all(d)])),tuples,worst};
})()
```
