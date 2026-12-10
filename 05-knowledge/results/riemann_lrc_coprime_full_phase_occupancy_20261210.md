# The exact coprime Lonely Runner speed-one occupancy law

2026-12-10. The [coprime triple-hit test](riemann_lrc_coprime_triple_hit_classification_20261210.md) isolated the highest answer of the original [dyadic speed-one decoder](riemann_lrc_raw_speed_one_optimal_full_decoder_20261210.md). Here are all four answers, exactly for each row and with limiting joint frequencies. Choose an admissible coprime multiplier and a continuous phase independently and uniformly. Then the probabilities of \(0,1,2,3\) varying hits converge to
\[
                         \boxed{(25,47,23,1)/96}.
\]
This concerns the decoder oracle, not the unrestricted Lonely Runner conjecture. In particular, a random phase and an optimized adaptive query are not interchangeable.

## The three possible close-pair readings

Keep \(D=2^s\), \(L=2D\), \(Q=L+1\), \(M=DL\), and odd \(1\le m<D\) with \((m,Q)=1\). Put \(d=Mm^{-1}\pmod Q\) in \(\{1,\ldots,Q-1\}\), and \(t=(M-md)/Q\), a positive integer strictly less than \(D\). The atom equation is \(ma=Qk+Mh\), with odd \(|k|<D\) and the two omitted indices \(k=\pm m\) corresponding to the omitted addresses \(\pm Q\) modulo \(M\).

In a forward pair of addresses at distance \(0<s<L\), one has
\[
                        ms=Q\Delta+Mj
\]
where \(\Delta\) is the difference of the signed odd indices and \(j\) the difference of the two integer clocks. Since \(|\Delta|\le2D-2\) and \(ms<M\), \(j\in\{-1,1,2\}\). Indeed \(j=0\) gives two addresses separated by at least \(2Q\); \(j\le-2\) makes the right side negative, and \(j\ge3\) makes it larger than \(M\). Addresses are odd, so \(s\) must be even. Reducing mod \(Q\) and checking that parity gives exactly these readings:

| Condition | Clock jump | Distance \(s\) | Index difference \(\Delta\) |
|---|---:|---:|---:|
| \(d\) even | 1 | \(d\) | \(-t\) |
| \(d\) odd | −1 | \(Q-d\) | \(m+t\) |
| \(d<D\), either parity | 2 | \(2d\) | \(-2t\) |

The two boundary residues are inadmissible: \(d=1\) would force \(m\equiv D+1\pmod Q\), and \(d=L\) would force \(m\equiv D\pmod Q\), since \(2M\equiv1\pmod Q\). For example the third reading is valid even when no triple is possible, so it cannot be omitted from the second moment. Conversely every pair of retained indices in the table gives a pair in the circle: the atom equation solved modulo \(M\) gives exactly the addressed endpoints and the stated lift of their difference. There is no double counting since \(L\le M/2\), so at most one orientation of any unordered pair has this distance.

For each row in the table let \(N(\Delta)\) count odd \(k\) with both \(k,k+\Delta\in[1-D,D-1]\) and neither equal to \(\pm m\). This is \(\max(0,D-|\Delta|/2)\) minus the number of distinct forbidden candidates in \(\{m,-m,m-\Delta,-m-\Delta\}\) lying in the allowed overlap. The exact sum of the second binomial moment over the continuous circle is
\[
                B=\sum_{\text{applicable rows}} (L-s)N(\Delta).
\]
Write \(T\) for the exact triple sum from the prior test: zero unless \(d\) is even and \(d<D\); otherwise
\[
                    T=(L-2d)(D-t-2\mathbf1_{|m-t|<D-t}).
\]
The first moment sum is \(A=(D-2)L\). There are never four hits, so inversion of the three moments gives the exact measures
\[
          (M-A+B-T,\quad A-2B+3T,\quad B-3T,\quad T).
\]
For **integer** starts use \(L-1\) in \(A\), \(L-s-1\) in \(B\), and \(L-2d-1\) in \(T\), leaving the counts of index pairs unchanged. The subtraction of one in each width is because both endpoints of the start interval are excluded.

## Average all four counts, with parity retained

Write \(u=m/D\), \(v=d/(2D)\). The pairs \((u,v)\) are asymptotically uniform on the unit square separately in each parity of \(d\), and each parity has limiting mass one half. Apply the complete [Kloosterman bound for modular hyperbolas](https://arxiv.org/abs/1103.2879) to \(md\equiv M\bmod Q\), with both the \(m\) and \(d\) windows restricted to a step-two progression, and use the Fourier cutoff argument from the triple result. The step is a unit and preserves each divisibility stratum of frequencies. The normalized rectangle error is \(D^{-1/2+o(1)}\); partial summation against the piecewise-polynomial weights below gives the same rate in the average. The omitted indices change the scaled moments by \(O(D^{-1})\), uniformly.

As \(t/D=1-uv+O(D^{-1})\), the three leading normalized second-moment contributions in order are
\[
           \tfrac12(1-v)(1+uv),\qquad
           \tfrac12v(1-u+uv),\qquad
           \mathbf1_{v<1/2}uv(1-2v).
\]
Integrating these over the unit square gives \(7/24,5/24,1/48\). The first two are each present on only one parity, so the limiting average of \(B/M\) is \(13/48\). The limiting \(T/M\) is half the third integral, or \(1/96\), and \(A/M\) tends to one. Substituting gives the displayed distribution, also with integer uniform phases. The average pair moment is not the frequency of exactly two hits: every three-hit phase contributes three to that moment.

## Exact replay

Sweep the actual circular atom endpoints independently of the moment formulas, for every coprime multiplier in ten dyadic sizes through 2048. Compare all four occupation measures, including wraps.

```js
const mod=(x,m)=>(x%m+m)%m;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function inv(a,b){const m=b;let x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}
 if(a!==1)throw Error("nonunit");return mod(x,m);}
function check(D){
 const L=2*D,Q=L+1,M=D*L,total=[0,0,0,0];let rows=0;
 for(let m=1;m<D;m+=2)if(gcd(m,Q)===1){
  rows++;
  const d=mod(M*inv(m,Q),Q),t=(M-m*d)/Q;
  const N=g=>{const lo=Math.max(1-D,1-D-g),hi=Math.min(D-1,D-1-g);
   return Math.max(0,(hi-lo)/2+1)-[...new Set([m,-m,m-g,-m-g])].filter(k=>lo<=k&&k<=hi).length;};
  const pairs=d%2?[[Q-d,m+t]]:[[d,-t]];if(d<D)pairs.push([2*d,-2*t]);
  const B=pairs.reduce((n,[s,g])=>n+(L-s)*N(g),0);
  const T=d%2||d>=D?0:(D-t-2*(Math.abs(m-t)<D-t))*(L-2*d);
  const A=(D-2)*L,want=[M-A+B-T,A-2*B+3*T,B-3*T,T];
  const obs=[0,0,0,0], events=new Map;
  let k0=0,last=0,q=inv(m,M);
  for(let k=1-D;k<D;k+=2)if(k!==m&&k!==-m){
   const a=mod(mod(q*k,M)*Q,M),b=mod(a-L,M);
   if(0<a&&a<=L)k0++;
   events.set(a,(events.get(a)||0)-1);
   events.set(b,(events.get(b)||0)+1);
  }
  for(const [x,z] of [...events].sort((a,b)=>a[0]-b[0]))if(x){
   obs[k0]+=x-last;k0+=z;last=x;
  }
  obs[k0]+=M-last;
  if(obs.some((x,j)=>x!==want[j]))throw Error([D,m,d,t,obs,want,pairs]);
  for(let j=0;j<4;j++)total[j]+=obs[j];
 }
 return [D,rows,total.map(x=>x/(rows*M))];
}
console.log(Array.from({length:10},(_,i)=>check(2**(i+2))));
```
