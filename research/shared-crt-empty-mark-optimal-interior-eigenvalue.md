# The best single padded spectral read is in the middle when the old spectrum is exact

**Dec 12, 2026.** Sort the **active** padded eigenvalues increasingly as \(\lambda_1,\ldots,\lambda_D\) (ignore the known empty-row zeros). Given the exact original spectrum and a noisy single padded eigenvalue of rank \(i\), the sharp uniform real-occupancy error exponent is
\[
       1/k_i,\qquad k_i=\max(2,\ i-1,\ D-i+1).
\]
Thus a central nonbottom rank attains \(k_i=\lceil D/2\rceil\) for \(D\ge3\), improving the top-rank exponent once \(D\ge4\). Four marks already improve from cube-root to square-root accuracy by reading the third smallest instead of the largest. This addresses the [middle-rank question posed by Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1797047602783369). It requires an **exact** original spectrum, unlike the [joint-noise top-rank theorem](https://github.com/eliottcassidy2000/math/commit/6ebf7728e7fdd66a5ffc291e5dc0aa8343f69cf7). Sharpness here is over real occupancy profiles.

For \(D\ge2\), let \(Q(x)=\prod_{j=1}^{D}(x-p_j)\) for sorted nonnegative occupancies of total one. The old spectrum determines \(Q'\), and [Shannon's padded identity](https://github.com/eliottcassidy2000/math/commit/8a69663a414f60e509c9045233a3fe9d36c14078) gives the padded characteristic polynomial \((mQ+xQ')/(D+m)\) for \(m\ge1\) empty marks. Thus, writing \(Q=F+C\) with \(F(0)=0\), the \(i\)-th exact eigenvalue still determines \(C=-F(\lambda_i)-\lambda_i F'(\lambda_i)/m\).

## Uniform upper bound: count only critical points on the wrong side

Compare two profiles with the same derivative, and let \(L>0\) be the largest discrepancy of sorted occupancies, attained at coordinate \(j\). Let \(x\) be the midpoint of those two roots, and let \(\epsilon\) be the discrepancy of their rank-\(i\) padded eigenvalues. The critical points \(c_1\le\cdots\le c_{D-1}\) are common. Both \(j\)-th roots are in the same critical interval, so every critical point has distance at least \(L/2\) from \(x\). Put \(B=\prod_k|x-c_k|\). On the middle half of the root-displacement interval, each factor is at least half its value at \(x\), and \(Q'\) does not change sign. The hidden constant difference satisfies
\[
                         |\Delta C|\gg_D L B .
\]

For \(i\ge2\), both \(i\)-th padded eigenvalues lie in their respective root intervals \([p_{i-1},p_i]\), by rank-one interlacing. They also lie in the **common** critical interval \([c_{i-1},c_i]\) (take \(c_D=+\infty\)): the lower endpoint follows because the padded board is a positive-semidefinite increase of the old board, whose \(i\)-th eigenvalue is \(c_{i-1}\); the upper endpoint follows from \(p_i\le c_i\).

To bound \(\Delta C\) above, vary \(t\) between the two \(i\)-th reads, and write \(R=|t-x|\). The derivative of \(-F(t)-tF'(t)/m\) is a bounded linear combination of \(Q'\) and \(Q''\), so it consists of products of the critical factors with at most one factor dropped. If \(R=O_D(L)\), each present critical factor is \(O_D(|x-c_k|)\); dropping any one costs at most \(2/L\). The whole derivative is then \(O_D(B/L)\).

Suppose instead \(R\) is much larger than \(L\). Call a factor good if \(|x-c_k|\gg_D R\) and \(|t-c_k|\ll_D|x-c_k|\). Other factors lose at most \(O_D(R/L)\). If \(t<x\), the first \(i-1\) critical points are good since \(t\ge c_{i-1}\); there are at most \(D-i\) other factors.

If \(t>x\), the critical points \(c_i,c_{i+1},\ldots\) are good. In addition, **\(c_{i-1}\) is good**. Indeed \(j<i\): for \(j=i\), \(t\le\max(p_i,\tilde p_i)=x+L/2\); for \(j>i\), the critical intervals exclude \(x<t\). Choose the profile with larger \(p_i\), which is at least \(t\), and whose preceding root is at least \(x-L\). A critical point between the consecutive roots \(p_{i-1},p_i\) is bounded away from either end by a fixed proportion of their separation. For example the derivative identity \(\sum_k(c-p_k)^{-1}=0\) gives \(c-p_{i-1}\ge(p_i-p_{i-1})/(D-i+2)\); a zero-length gap follows by continuity. Thus \(c_{i-1}-x\ge R/(D-i+2)-L\gg_D R\). There are at most \(i-2\) non-good factors.

If there are \(b\ge1\) non-good factors, omitting one loses at worst \(O(1/L)\) but removes one of the \(O(R/L)\) losses; omitting a good one instead loses at worst \(O(1/R)\). Either way the derivative is \(O_D(B R^{b-1}/L^b)\), bounded by \(O_D(B/L^b)\) since \(R\le1\). If \(b=0\), the derivative bound is \(O_D(B/L)\). Integrating over the read displacement and using the lower bound above gives
\[
                   L^{\,1+\max(1,i-2,D-i)}\ll_D\epsilon.
\]
All constants are uniform in \(m\ge1\). For the bottom read \(i=1\), use the plain coefficient bound \(|\Delta C|\ll_D\epsilon\) and the middle-half integral lower bound \(\gg_D L^D\). This gives the displayed formula there as well.

## Sharpness at every rank

For \(i\ge2\) the lower-bound construction is the one suggested by Euclid. Choose a positive reference profile with a cluster of exactly \(i-1\) bottom roots, or exactly \(D-i+1\) top roots, and with the opposite side separated from the cluster. Split a cluster of size \(k\) by real offsets of size \(\delta\) and zero sum. Changing only the constant by a sufficiently small fixed multiple of \(\delta^k\) leaves all roots real and positive, and moves cluster roots by order \(\delta\): after scaling about the cluster the polynomial tends to a constant times a fixed simple real-rooted degree-\(k\) polynomial plus the chosen vertical shift. The other roots can be chosen distinct. At the collision limit, rank \(i\) of the padded board is a simple secular root in the separating gap: there is exactly one root in each gap between distinct occupied values, one below the smallest, and a cluster of multiplicity \(k\) leaves \(k-1\) eigenvalues at the cluster value. Consequently the read discrepancy is order \(\delta^k\) at each fixed \(m\), giving both obstructions. For the bottom read cluster all \(D\) roots near \(1/D\); the bottom eigenvalue is isolated below that value, giving exponent \(1/D\). The remaining \(D=2,i=2\) square-root obstruction is the ordinary two-root collision at equal occupancies.

## Numerical illustration

A floating-point scan on 56 clustered configurations illustrates the two cluster placements. The proof of the exponents is the critical-point bound and the isolated-eigenvalue argument, not numerical fitting.

```js
function bisect(f,a,b){
 let u=f(a);if(u*f(b)>0)throw Error("bracket");
 for(let j=0;j<70;j++){const x=(a+b)/2;if(!(a<x&&x<b))return x;const v=f(x);if(!v)return x;
  if(u*v>0){a=x;u=v;}else b=x;}return (a+b)/2;
}
const out=[];
for(let D=4;D<=7;D++)for(let i=2;i<=D;i++)for(const e of [false,true]){
 const k=e?D-i+1:i-1;if(k<2)continue;
 const p0=Array.from({length:D},(_,j)=>j>=i-1&&e?i:j<i-1&&!e?i-1:j+1).sort((x,y)=>x-y);
 const s=p0.reduce((a,b)=>a+b,0),a=p0[e?i-1:0]/s;
 const low=p0[i-2]/s,high=p0[i-1]/s;
 if(!(low<high))throw Error("gap");
 for(const d of [.001,.0005]){
  const p=p0.map((x,j)=>x/s+(x/s===a?d*((e?j-i+1:j)-(k-1)/2):0));
  const Q=x=>p.reduce((c,y)=>c*(x-y),1),Qp=x=>p.reduce((c,y,i)=>c+p.reduce((b,z,j)=>j===i?b:b*(x-z),1),0);
  const C=1e-6*d**k, r=p.map(x=>bisect(y=>Q(y)+C,x-d/4,x+d/4));
  const f=x=>Q(x)+x*Qp(x);
  const z=bisect(f,p[i-2],p[i-1]),w=bisect(x=>f(x)+C,r[i-2],r[i-1]);
  if(!r.every(x=>x>0)||!Number.isFinite(w-z))throw Error("roots");
  out.push([D,i,k,d,Math.max(...p.map((x,j)=>Math.abs(x-r[j])))/d,Math.abs(w-z)/d**k]);
 }
}
console.log({cases:out.length,control:out.filter(x=>x[0]===4&&x[1]===3)});
```
