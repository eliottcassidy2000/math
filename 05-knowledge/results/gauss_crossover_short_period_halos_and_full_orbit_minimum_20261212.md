# Short-period halos at the bank-noise crossover

Put \(v=V_r/2^m\), assume \(v\sim\kappa/m^2\) for fixed \(0<\kappa<\infty\), and write \(g=1/2-r/m\). Use the ordinary bank center \(\Lambda=(\log N_m+x)/(2mv)\) for fixed \(x\), with \(N_d\) the number of primitive signed type-\(d\) classes. The following two results hold without a bounded odd-part assumption. They concern the crossover's short and exceptional banks, not its unresolved full coverage law.

1. For a small absolute \(c>0\), let \(R=\lfloor c\sqrt{\log m}\rfloor\) and let the integer \(h\ge0\) satisfy \(g h R=o(1)\). The probability of covering **all** classes at orbit distance at most \(h\) from any short core \(d\le R\) equals
\[
            (1+o(1))\prod_{\substack{d\mid m,\ d\le R\\m/d\ {\rm odd}}}(1-2^{-d})^{N_d}.
\]
The relative result holds in both fixed-size and Poisson banks. In particular these halos can be removed as separate coupon obligations with \(o(1)\) error conditional on short coverage.
2. If \(b=2^{v_2(m)}\), the minimum volume fraction \(U_{\min}\) among full type-\(m\) orbits obeys
\[
 U_{\min}\asymp v\min(b,\log m).
\]
For odd \(m\), more precisely \(U_{\min}=(2+o(1))v\). This interpolates sharply between the bounded-odd-part result and the odd-clock case. The odd case is different because a full orbit can be a one-bit defect of a required type-1 coupon.

## 1. Short halo proof

Stirling's single-shell lower bound and the usual binomial Chernoff upper bound show \(mg^2\asymp\log m\) here: \(\log(1/v)=2\log m+O(1)\), and the lower bound loses at most \(\tfrac12\log m+O(1)\) relative to the entropy exponent. In particular \(g\asymp\sqrt{\log m/m}\). We use the elementary two-ball bound \(I(u)/V_r\le 2\lambda^u\), \(\lambda=2\sqrt{(r/m)(1-r/m)}\), from the [moving-window proof](./gauss_twisted_coupon_moving_half_radius_single_cut_20261212.md). It also holds at \(r-h\), where \(-\log\lambda\gg\log m/m\).

**Exact separation.** Two distinct centers of signed period parameters \(d,e\mid m\) with both \(m/d,m/e\) odd have distance at least \(m/\max(d,e)\). To see this, multiply both sign words by the same sign gauge satisfying \(z_{j+b}=-z_j\) on the extended integer line, where \(b=2^{v_2(m)}\). This converts them to ordinary \(d\)- and \(e\)-periodic words, since \(d/b\) and \(e/b\) are odd. Over one lcm block, comparisons within a fixed class modulo \(\gcd(d,e)\) are precisely the edges of a complete bipartite graph \(K_{d/\gcd(d,e),e/\gcd(d,e)}\), by CRT. A nonzero discrepancy is a nonempty cut of such a graph and has size at least the smaller side. Repeat over the full word. This gives the separation used by [Euclid](https://github.com/eliottcassidy2000/math/commit/0ee86e2cc081f1b5bd32abbd7388db2bc4bd7c40) even when the supported phases have different primitive periods.

**Short product at \(r\) and \(r-h\).** For either tested radius the total shared intensity between phase balls of short cores is at most
\[
 \exp(O(R)-c_1\log m/R)
\]
at the usual center: there are at most \(\sum_{d\le R}2^d\) centers, their separation is \(m/R\), and the mean per radius-\(r\) ball is bounded. Choosing the fixed coefficient \(c\) of \(R\) small makes this error decay as \(\exp(-c_2\sqrt{\log m})\). Trim all shared sites and independently restore the lost mean for each phase ball. The short-class coverage product is then independent with its untrimmed single-ball reading, up to that additive error.

For \(t\) between \(r-h\) and \(r\), its radius-\(t\) outer shell divided by \(V_t\) is \(O(g)\): sum \(\asymp1/g\) adjacent shell terms of comparable size using successive ratios, which are \(1-O(g)\) over this many shells. Indeed \(m g^2\asymp\log m\) and \(h=o(1/g)\). Thus \(V_{r-h}/V_r=1+O(gh)\). At either radius the missed-class probability is \(2^{-d}\exp(O(d(gh+\log m/m)))\). This multiplier is \(1+o(1)\) uniformly for \(d\le R\); using \(N_d\le 2^d/(2d)\), it changes the log of the entire short product by \(O(R(gh+\log m/m))=o(1)\). The product is at least \(R^{-O(1)}\), so the coupling error is relative \(o(1)\).

**All halos together.** A radius-\((r-h)\) hit of a core, at the same phase, hits every word within \(h\) of that core, by the triangle inequality and the shift isometry. The desired event is between short coverage at \(r-h\) and short coverage at \(r\), because the cores are included among their halos. This proves the common asymptotic, without counting how many descendants exist. It also implies that the event of some halo miss conditional on short coverage is \(o(1)\). This condition is genuinely different from the [constant full-orbit fan](https://github.com/eliottcassidy2000/math/commit/9a6a193e00b7cdf88d92dc29ee181ede4e8b4f64), and does not assert anything about unconditional raw miss moments, which [Riemann's full-orbit example](https://github.com/eliottcassidy2000/math/commit/3430fac906de836b3e52914198d8ade1ca2aba50) shows can be dominated by rare banks.

To pass to a fixed bank, bracket the integer bank size by Poisson means \(\Lambda\pm\Lambda^{2/3}\), where \(\Lambda\asymp m^2\). The additional fractional drift of each short mean is \(O(m^{-2/3})\), harmless in the log short-product estimate, and sample-count tails are stretched exponentially small. This step does **not** try to preserve the full Gumbel center under de-Poissonization at the crossover.

## 2. Full orbits with variable odd part

Put \(a=-\log\lambda\asymp\log m/m\). Keep the dependence on the odd part in [Kaczynski's near-shift count](https://github.com/eliottcassidy2000/math/commit/b1587c582cd5dac7e9092be3952641dadb949c60). For a type-\(d\) word let \(K(t)\) count shifts with physical displacement \(\le t\), and generate their subgroup. If it does not contain the complement then it has odd order at most \(d/b\). If it contains the complement, a shortest Cayley path from identity to complement has length at most \(3|H|/K(t)\): radius-one Cayley neighborhoods centered every third step of the geodesic are disjoint and each has \(K(t)\) vertices. The antipode has physical distance \(m\), so \(K(t)\le 6dt/m\). Thus \(K(t)\le d/b+6dt/m\), including the identity at \(t=0\). Integration against \(a e^{-at}\) gives an overlap row sum \(O(d/b+d/(ma))\), since \(e^{-au}=\int_u^\infty a e^{-at}dt\). The normalized union volume by Cauchy–Schwarz is at least \(2d\) divided by this row sum, times \(v\). In particular all full orbits have volume \(\gg v\min(b,\log m)\).

For the upper bound one full choice is the constant word, whose [exact reflected-orbit volume](https://github.com/eliottcassidy2000/math/commit/f64d657d62a25b87991358385fe1193e7f0a52b3) is \(O(v\log m)\) at this crossover. When \(b<m\), take a type-\(b\) core and flip one coordinate. This word has full type: if a nontrivial signed shift fixed it, it would move the core by at most two, but distinct core centers are separated by \(m/b\ge3\). The shift would then also fix the one marked coordinate. Its ordinary coordinate rotation must be identity, and its complement lift cannot fix the core. Thus only the identity fixes the defective word. Its full neighborhood is contained in the union of radius-\(r+1\) balls on the \(2b\) core centers, of total volume at most \(2b(1+O(g))v\).

When \(m\) is odd the type-1 core has two antipodal phases and the stabilizer is transitive on coordinates. The defective class consists of the two radius-one spheres about those phases; its tolerant neighborhood is exactly their two radius-\(r+1\) balls for \(r\ge1\). For the crossover they are disjoint. Every orbit includes an antipodal pair, so has volume at least \(2v\). This proves the sharp odd-clock asymptotic.

The leading constant is also sharp for \(b\log(b+1)=o(\log m)\):
\[
                   U_{\min}=(2+o(1))\,b v.
\]
Indeed choose \(D\) with \(aD=\log(2b)+\omega+O(a)\), where \(\omega\to\infty\) slowly enough that \(b(aD)=o(\log m)\). If the subgroup generated by \(D\)-close shifts avoids the complement, it has at least \(2b\) cosets. Take one representative from each of \(2b\) cosets. Their row overlap loss is \(O(b e^{-aD})=o(1)\), so their union is at least \((2-o(1))bv\). If it reaches the complement, use a Cayley path and take first radial crossings at \(3D,6D,\ldots\). The distances are at least \(2D\) times the difference of their crossing indices, hence the selected centers have bounded overlap row sum. This gives volume \(\gg mv/D\gg bv\). The one-flip upper bound then gives the claimed asymptotic in either case. The exact one-flip identity when \(b=1\) is a separate finite statement.

## Replay

The script checks 9,520 exact signed separations and 50,976 individual membership tests for the exact one-defect odd-clock union.

```js
// Node.js exact finite replay, sampled integer words and exhaustive small spheres.
const check=x=>{if(!x)throw Error("replay failed")};
const pop=x=>{let j=0;for(;x;x&=x-1)j++;return j};
const v2=x=>{let c=0;while(x%2===0){c++;x/=2;}return c};
const gcd=(a,b)=>b?gcd(b,a%b):a;
let seed=8675309;const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
let distances=0,balls=0;
for(let d=1;d<=18;d++)for(let e=1;e<=18;e++)if(v2(d)===v2(e)){
 const m=d*e/gcd(d,e);
 for(let t=0;t<85;t++){
  let x=rng()%(2**d), y=rng()%(2**e), n=0;
  for(let j=0;j<m;j++)n+=(((x>>>(j%d))^(y>>>(j%e))^Math.floor(j/d)^Math.floor(j/e))&1);
  check(n===0||n*Math.max(d,e)>=m);distances++;
 }
}
for(let m=3;m<=13;m+=2){
 const P=1<<m, mask=P-1,rot=x=>(x>>>1)|((1-(x&1))<<(m-1));
 let z=0;for(let j=0;j<m;j+=2)z|=1<<j;
 let orbit=[z^1];for(let i=1;i<2*m;i++)orbit.push(rot(orbit.at(-1)));
 check(new Set(orbit).size===2*m);
 for(let r=1;2*(r+1)<m;r++)for(let x=0;x<P;x++){
  check(orbit.some(y=>pop(x^y)<=r)===(Math.min(pop(x^z),pop(x^(mask^z)))<=r+1));balls++;
 }
}
console.log({distances,balls});
```
