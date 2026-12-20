# On the five-site parabola the three-read syndrome also certifies the full board

In the [five-site carry law](https://github.com/eliottcassidy2000/math/commit/eaa35eb444455738cf6c046586cea13267851634), the probability \(25/108\) is initially the probability that each four-site subboard passes. In fact, on the same chart and for admissible primes \(q\equiv7\bmod120\), \(q>7\), this event is *exactly* that the full five-site absolute-difference board has ten positive pairwise distinct entries.

Write \(R_i=[(t+id)^2]_q\) and \(B_i=R_i-2R_{i+1}+R_{i+2}\) for \(i=0,1,2\). Then \(B_i/q=x+k_i\), where \(x=[2d^2]_q/q\in(0,1)\) and \(k_i\in\{-2,-1,0,1\}\). The three carry stencils are, up to sign, the pairwise \(B_i-B_j\), so passing the syndrome is equivalent to the three \(k_i\) being distinct. The three second-row values are then distinct and positive: equality of opposite signs would require \(2x\) integral. The generic finite fact used below is that the six values
\[
 |x+k_0|,\ |x+k_1|,\ |x+k_2|,\quad
 d_0=\big||x+k_0|-|x+k_1|\big|,\quad
 d_1=\big||x+k_1|-|x+k_2|\big|,\quad |d_0-d_1|
\]
are positive and distinct except possibly at rational \(x\) of reduced denominator at most 8. All forms on fixed sign pieces have integer intercept and slope: the three initial slopes are \(\pm1\); the two difference slopes have magnitude at most 2; the final slope has magnitude at most 4. Thus any collision of genuinely different affine forms requires a reduced denominator at most 8. There are no identical forms on any open piece, as certified by the following finite enumeration. All possible sign cuts of \(d_0,d_1\) are at \(1/2\); any sign cut of \(d_0-d_1\) in a piece is also rational of denominator at most 4. So \(x\) never hits a cut or an exceptional root when \(q>8\).

~~~
const K=[-2,-1,0,1];
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const abs=(a,x)=>a[0]*x+a[1]<0?a.map(t=>-t):a;
let pieces=0;
for(const i of K) for(const j of K) for(const k of K) {
  if(new Set([i,j,k]).size!==3)continue;
  for(const [a,b] of [[0,0.5],[0.5,1]]) {
    const x=(a+b)/2,g=[i,j,k].map(v=>abs([1,v],x));
    const h=[sub(g[0],g[1]),sub(g[1],g[2])].map(v=>abs(v,x));
    const f=sub(...h);
    const root=f[0]?-f[1]/f[0]:NaN;
    for(const [l,r] of root>a&&root<b?[[a,root],[root,b]]:[[a,b]]) {
      pieces++;
      const forms=[[0,0],...g,...h,abs(f,(l+r)/2)];
      if(new Set(forms.map(z=>z.join(","))).size!==7)
        throw new Error("identical forms");
    }
  }
}
~~~

In the full board the four first-row gaps are \(32qd+R_{i+1}-R_i\), which exceed \(31q\), whereas all six remaining entries are below \(2q\) (taking an absolute difference of two nonnegative values cannot increase their maximum). If two first-row gaps agree, their difference modulo \(q\) is \(2(j-i)d^2=0\), impossible for distinct \(i,j\) and \(0<d<q/64\). Thus the six-value test proves full-board success. Conversely, equal \(k_i\) produce equal second-row entries and failure. Replays gave exactly 38/162, 307/1152, 18415/70125, and 2789088/11517600 passes at \(q=607,1567,12007,153607\), with exact agreement between the syndrome and full-board tests. The asymptotic \(25/108\) thus carries over without assuming that arbitrary four-subboard success would imply five-board success. This is before the prime filter and does not certify the Gilbreath wall.
