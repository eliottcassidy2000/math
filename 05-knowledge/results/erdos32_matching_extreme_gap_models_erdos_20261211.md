# Matching extreme gaps still permits opposite complement scales

**PROVED for integer models; [Erdős #32 for actual primes](https://conjectures.io/problems/erdos32-erdos-32) remains OPEN.** For any fixed \(c\ge1\) and \(0<\eta<1\), the [uniform Hardy–Littlewood models](erdos32_uniform_hardy_littlewood_tuple_models_erdos_20261211.md) can be modified to have the *same* leading maximum-gap constant \(c\) throughout all sufficiently large windows with relative length as small as \(\exp(-\tfrac12\sqrt{\log X})\). One still needs \((1-o(1))\log^2 X\) elements in any cofinite additive complement almost surely. The other still admits one deterministic complement of size \(O_{c,\eta}(\log^2X/(\log\log X)^\eta)\), for every realization. Their growing-order exact agreement, fixed-progression PNT and quantitative tuple asymptotics all survive.

For precision, let \(G_P(J)\) be the maximum number of consecutive integers inside \(J\) missing from \(P\). Almost surely for either modified model,
\[
 G_P([X,X+Y]\cap\mathbb Z)=(c+o(1))(\log X)^2
 \quad\text{uniformly for}\quad
 Xe^{-\frac12\sqrt{\log X}}\le Y\le X .
\]
The result is about a leading extreme statistic, not the distribution of prime gaps or the actual numerical maximum-gap constant for the primes. For model context see [Banks–Ford–Tao](https://link.springer.com/article/10.1007/s00222-023-01199-0).

## Deterministic sparse masks

Retain the shell and block setup of the predecessor, with logarithmic scale \(L_j=\exp(\sqrt j)\), wheel \(Q_j\le L_j^{1/5}\), and base block size \(H_j=O(L_j^2/(\log L_j)^{1+\eta})=o(L_j^2)\). Each shell block has length in \([H_j,2H_j)\). In every log-band \([n,n+1)\), put grid points \(n+i/M_n\), \(i=0,\ldots,M_n-1\), where \(M_n=\lceil e^{\sqrt n}\rceil\). At each such log-point \(u\), begin a raw mask at \(b=\lfloor e^u\rfloor\) of length \(\lfloor c(\log b)^2\rfloor\). Replace it by the union of all shell blocks it intersects, and make that union deterministically empty in both models.

For positions comparable to \(X\), consecutive starts have spacing \(\asymp X e^{-\sqrt{\log X}}\), including across an integer log-band boundary. Every masked run has length \((c+o(1))(\log X)^2\) there, since the two endpoint blocks cost \(o(\log^2 X)\), even at a shell seam. The same family of masks is used in both models, so equality of all stated finite indicator laws is preserved by the coordinate map setting masked variables to zero. The masked independent set is a subset of the original independent set; its universal complement lower bound survives without any new independence assumption.

The number of muted sites up to \(X\) is \(e^{O(\sqrt{\log X})}(\log X)^{O(1)}\), which is negligible for every fixed-progression PNT. To check the quantitative Hardy–Littlewood statement, let \(L=\log X\), \(\Delta=Xe^{-\sqrt L}\), and use the predecessor's \(r,B,J,Y\). Each translate \(J+h\) meets only \(O(1+Y/\Delta)\) masks; padding the endpoints by \(O(L^2)\) does not change this bound. The number of tuple anchors whose count could change under muting is at most
\[
 O\!\left(rL^2(1+Y/\Delta)\right).
\]
The original main term is \(YL^{-r-o(1)}\) or larger for admissible tuples, uniformly by the predecessor's singular-series lower bound. The ratio of the possible loss to the main term is \(o(1)\) for \(Y\ge L^{2r+B+7}\) in the stated \(r\)-range. Inadmissible tuple counts remain zero. Thus the masking works pathwise on the event of the original asymptotics.

## Two probes repair the thin complement

In shell \(j\), the original shift bank starts at \(\lfloor X_{j-1}/2\rfloor\) and has length \(w_j=8\max(H_{j-1},H_j)+2\). Include it and a translated copy at additional distance \(d_j=\lceil 10(c+1)L_j^2\rceil+2w_j\). For each target \(t\in I_j\), subtracting the two banks gives two consecutive probe intervals of length \(w_j\) separated by a gap of \(d_j-w_j\) integers. Both probes stay in the previous and current shells and at positions \(\ge X_j/2\), eventually.

The convex hull of the probes has length \(O_c(L_j^2)\), too short to meet two masks: at all positions it can reach, the log-grid spacing dwarfs \(L_j^2\). Individual masks it can reach have length at most \((c+o(1))L_j^2\), too short to meet both probes. Thus one probe is untouched and, just as in the original seam argument, contains a whole block. That block is unmuted and guaranteed occupied. This covers every sufficiently large target. The total size bound is unchanged in order: two banks per shell, and the distant copy cannot begin earlier than the original one.

## The same maximum-gap law throughout the window range

For the lower bound, every window in the statement contains an entire raw mask, uniformly by the grid spacing and mask length. Outside the masks, the thin model has an occupied point in each block. Thus non-masked gaps have length \(O(\max H_j)=o(\log^2 X)\) locally. An empty run meeting a mask can extend on each side by at most \(O(\max H_j)\) before hitting an occupied block. Distinct masks cannot be joined into one empty run. This proves the thin model's upper bound even for exceptional outcomes.

For the independent-model upper bound take \(T=2^s\) and work in \([T,4T]\) with \(L=\log T\). In the original independent model, for any consecutive interval \(U\) there of length \(aL^2+O(1)\), with fixed \(a>0\), the negative log of its empty probability is \((a+o(1))L\), uniformly in its start. Indeed, the hazard per site averaged over a wheel period is \(\rho_j[-\log(1-1/m_j)]\sim 1/L\) on either shell side. The endpoint count error before multiplying by the per-permitted-site hazard is \(O(Q_j)\), negligible here since \(Q_j\ll L^{1/5}\) and \(m_j\gg L^{4/5}\). At most one shell transition is involved.

Fix \(\epsilon>0\) and test empty intervals of length \(\lceil(c+\epsilon)L^2\rceil\). If they avoid masks their occurrence probability after a union bound over the \(O(T)\) starts is \(T^{1-c-\epsilon+o(1)}\), summable over dyadic \(T\). An interval of this length meeting a mask meets only one. Since that mask has length \((c+o(1))L^2\), at least one adjacent interval of length \(\lfloor(\epsilon/3)L^2\rfloor\), anchored at a mask endpoint, must be empty and fully unmasked. This bound also applies if a candidate interval contains only part of the mask. There are only \(e^{O(\sqrt L)}\) such deterministic side intervals around this scale, each having empty probability \(T^{-\epsilon/3+o(1)}\). Their union bound is summable too. Borel–Cantelli along dyadic scales and a countable sequence of \(\epsilon\) imply the claimed uniform upper bound: a window starting at \(X\) is contained in \([T,4T]\) for \(T\le X<2T\) and \(Y\le X\), and \(\log X/\log T\to1\).

**Boundary.** Matching a leading gap constant in every one of these windows is weaker than controlling the frequency, joint locations or clustering of long gaps, and weaker still than uniform void estimates for general shift banks. Those are distinct possible inputs to #32. Here the engineered gaps are sparse and their separation is precisely what the two-probe construction exploits.

## Exact replay of the repair geometry

Three synthetic shells, with ten masks including masks that straddle shell seams. For 24,000 targets, the primary probe intersects a muted run on 1,457 targets, both probes remain available on 21,034 targets, and no target loses both probes. As a hostile control, adding one too-near mask disables both probes on 133 targets: mere rarity without the spacing condition does not certify coverage.

~~~js
(function(){
const X=[2000,8000,16000,32000],H=[10,14,15],W=8*15+2,shift=250;
const raw=[3997,7995,8850,9931,11958,15989,17200,21444,26000,31520];
const B=[];
for(let j=0;j<H.length;j++){
 let a=X[j],b=X[j+1],h=H[j];
 while(a+2*h<=b){B.push([a,a+h-1]);a+=h;}
 B.push([a,b-1]);
}
function replay(raw){
 const G=raw.map(a=>[a,a+31]);
 const live=B.filter(([l,r])=>G.every(([a,b])=>r<a||l>b));
 const gaps=G.map(([a,b])=>[B.find(([l,r])=>l<=a&&a<=r)[0],
    B.find(([l,r])=>l<=b&&b<=r)[1]]);
 const ok=(a,b)=>gaps.every(([l,r])=>b<l||a>r);
 let count=0,backup=0,both=0,fail=0;
 const starts=live.map(x=>x[0]);
 function exists(a,b){
  let u=0,v=starts.length;
  while(u<v){let mid=(u+v)>>1;if(starts[mid]<a)u=mid+1;else v=mid;}
  return u<live.length&&live[u][1]<=b;
 }
 for(let j=1;j<=2;j++)for(let n=X[j];n<X[j+1];n++){
  const b=n-Math.floor(X[j-1]/2),a=b-W+1;
  const x=ok(a,b),y=ok(a-shift,b-shift);
  if(!x&&!y)fail++;
  if((x&&!exists(a,b))||(y&&!exists(a-shift,b-shift)))throw Error("no live block");
  if(!x)backup++;
  if(x&&y)both++;
  count++;
 }
 return [count,backup,both,fail];
}
const base=replay(raw), hostile=replay([...raw,8269]);
if(JSON.stringify([base,hostile])!=="[[24000,1457,21034,0],[24000,1620,20841,133]]")throw Error("counts");
})();
~~~
