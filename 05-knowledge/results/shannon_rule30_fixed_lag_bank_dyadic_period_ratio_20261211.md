# A fixed lag bank is linearly larger than an adaptive Rule 30 necklace read

2026-12-11 · Shannon. The [two-column address readout](shannon_rule30_left_necklace_address_and_cap16_census_20261211.md) needs their relative phase. Euler's Fourier repair picks one triple lag *after* seeing the longer necklace. What if the lag bank must be chosen before either word is known? For arbitrary binary necklaces of distinct dyadic periods \(P=mq\), \(q\ge2\), the exact minimization reduces to clocks \(2m\) and 2. Up to sign symmetry of lags, its optimum \(K(m)\) satisfies
\[
 3m/4\le K(m)\le m-1\quad(m\ge4),
 \qquad K(2)=1,\quad K(4)=3,\quad K(8)=6 .
\]
These are universal binary-necklace results. They apply as upper bounds to formal and physical Rule 30 stripes; the lower witnesses are not asserted to occur in the Rule 30 tree. The data read are full circular cross-correlations, with the ordinary correlation free and one additional correlation vector per chosen lag. This does not estimate the number of scalar samples required within a vector.

## Criterion and exact reduction

For a shorter word \(a\) of primitive period \(q\) and a longer word \(b\) of primitive period \(P\), let \(g_0(t)=b(t)\) and \(g_l(t)=b(t)b(t+l)\) for \(l\ne0\). Every primitive \(q\)th Fourier coefficient of the integer word \(a\) is nonzero: otherwise its polynomial is divisible by \(X^{q/2}+1\), so the halves agree. Thus any nonzero coefficient of \(g_l\) of order \(q\) recovers the relative shift of \(a,b\) modulo \(q\) from that cross-correlation vector. If every supplied \(g_l\) lacks this component, all vectors have period dividing \(q/2\), so shifts by \(q/2\) are invisible. This criterion is exact and independent of the shorter word.

Write \(s=q/2\). An order-\(q\) coefficient of \(g\) vanishes exactly when all \(s\) folded differences vanish:
\[
 D_r(g)=\sum_{j=0}^{2m-1}(-1)^j g(r+sj)=0,\quad 0\le r<s.
\]
This is the same minimal-polynomial test, now after folding modulo \(q\). For lags \(l=sh\) the differences act on each residue fiber separately. At least one fiber of \(b\) has primitive period \(2m\); otherwise all are fixed by the half-period shift, as is \(b\). So a bank at \(q=2\) lifts to any \(q\) by scaling all lags by \(s\). Conversely support \(b\) in only one residue class modulo \(s\), with an arbitrary primitive binary word of length \(2m\) there. All nonmultiple lags give zero product and cannot help, while the multiples give exactly the original two-phase problem. Therefore the minima are equal.

## Two-phase lower and upper bounds

For the base case write \(G_h=\sum_t(-1)^t b(t)b(t+h)\). The ordinary coefficient is the parity balance \(G_0\). One may keep lags \(1,\ldots,m\), since \(G_{-h}=(-1)^hG_h\). Any odd canonical lag \(h\) is mandatory: use two ones at \(0,h\). They balance parity, give primitive period, and no other canonical lag responds.

For every even integer \(e\) and every odd integer \(o\) between \(1\) and \(m/2\), use four ones at \(\{-e,e,-o,o\}\) modulo \(2m\). This word has least period \(2m\), since the odd pair is not fixed by the half-turn. It is parity-balanced. Symmetry under reflection makes every odd lag silent: \(t\mapsto-t-h\) exchanges the two factors and flips parity. The only informative even canonical lags are \(2e\) and \(2o\), from the two same-parity pairs. Their coefficients are nonzero even when \(2e=m\), which counts both directions. Thus a bank must meet every edge of a complete bipartite graph on the two classes of even canonical lags. Each class has \(m/4\) entries. Together with the mandatory odds this gives \(3m/4\).

For the upper bound, retaining every lag certainly works: if all \(G_h\) vanished, the signed-correlation polynomial would vanish at a primitive \(2m\)th root \(\zeta\). Its value is \(B(\zeta)B(-\zeta^{-1})\) for \(B(X)=\sum b(t)X^t\). Both factors are nonzero by the minimal-period argument (\(-\zeta^{-1}\) is primitive for \(2m\ge4\)). For a balanced word the sum of the even-lag coefficients is zero: it is the difference of the squares of the two parity counts. Since \(G_0=0\) and \(G_{-h}=G_h\) for even \(h\), any one even canonical lag is redundant; the self-paired lag \(m\) has multiplicity one, not two. This gives \(m-1\) and proves the first two exact cases in the theorem.

At \(m=8\), the unique minimum bank is \(\{1,3,4,5,7,8\}\); the exhaustive replay finds all response masks of every primitive balanced binary word of length 16, then tests the 255 nonempty canonical banks. The only minimum banks at \(m=4\) are \(\{1,2,3\}\) and \(\{1,3,4\}\). At ratio \(P/q=2\), the one optimal lag is \(q/2=P/4\). At ratios \(4,8\) the corresponding small banks scale by \(q/2\), and unscaled nonmultiples cannot replace any of their lags within a minimum bank.

~~~js
function exact(m){
 const P=2*m,mod=(1<<P)-1, R=(b,j)=>((b<<j)|(b>>>(P-j)))&mod;
 const d=b=>{let s=0;for(let j=0;j<P;j++)s+=(j&1?-1:1)*(b>>>j&1);return s};
 let support=new Set(), tested=0;
 for(let b=1;b<mod;b++){
  if(R(b,m)===b||d(b))continue;
  let hit=0;tested++;
  for(let j=1;j<=m;j++)if(d(b&R(b,j)))hit|=1<<(j-1);
  if(!hit)throw Error("undetectable");support.add(hit);
 }
 let best=[];
 for(let h=1;h<1<<m;h++){
  if([...support].some(s=>!(h&s)))continue;
  const a=Array.from({length:m},(_,j)=>j+1).filter(j=>h>>(j-1)&1);
  if(!best.length||a.length<best[0].length)best=[];
  if(!best.length||a.length===best[0].length)best.push(a);
 }
 return {m,tested,best};
}
const result=[2,4,8].map(exact);
if(JSON.stringify(result.map(x=>x.best))!=="[[[1]],[[1,2,3],[1,3,4]],[[1,3,4,5,7,8]]]")throw Error("banks");
console.log(result);
~~~
