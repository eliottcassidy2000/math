# Erdős #50: a uniform log-exponent 5.045 from an almost-all prime theorem

**Proved using published prime estimates.** Let \(\mu\) be the log-totient distribution. Uniformly for intervals \(I\) in an interior compact set and \(h=|I|\) small,
\[
                        \mu(I)\gg h/(\log(1/h))^{5.045}.
\]
This improves the [pointwise-prime staircase](erdos50_full_prime_density_staircase_20261211.md), which gives 5.887 with published uniform estimates and 5.758 with the deeper preprint staircase. The gain is a **uniform two-step renewal**: an arbitrary residual first makes a shallow move, after which almost every reachable prime landing has the stronger almost-all prime count. It makes no conclusion about a finite positive derivative.

## 1. Sampling the almost-all theorem from a shallow move

Write \(a_p=-\log(1-1/p)\), \(r'=r-a_p\), \(t=\log(1/r)\), and \(u=\log(1/r')/t\). Use the shallow range \(1.001\le u\le1.152\). Its first-prime kernel has limiting coefficient one by [Guth–Maynard, Corollary 1.3](https://arxiv.org/abs/2405.20552): the inverse interval lengths there are far above the uniform threshold. At the next residual \(r'\), the new prime origin is the real number \(x'=1/(1-e^{-r'})\).

In each dyadic shell \(X\le x'\le2X\), the first-prime origins \(x'(p)\) have separation at least a constant times \(\Delta=r^2X^2\). Indeed \(p\asymp1/r\), \(d(r-a_p)/dp=1/[p(p-1)]\), and the absolute derivative of the inverse prime map is \(\asymp X^2\). This also holds between successive admissible integers in the shell, since the inverse map is monotone and stays in the shell between endpoints. The shallow range ensures
\[
           1\ll \Delta\ll X^{0.264},\qquad \Delta\to\infty
\]
with uniform constants: the lower endpoint \(u>1\) is fixed and \(2-2/1.152<0.264\). Give each candidate origin a disjoint interval of length \(c\Delta\) inside the shell, truncating one-sided at the shell boundary.

Apply [Guth–Maynard, Corollary 1.4](https://arxiv.org/abs/2405.20552) for integer starting points in \([X,2X]\), at every member of a fixed multiplicative grid of lengths between \(X^{0.267}\) and \(X^{0.985}\). A fixed mesh ratio arbitrarily close to one costs only \(O(\log X)\) grid points. For each length the exceptional count is \(O(Xe^{-(\log X)^{1/4}})\), so their union has size \(O(X\log X\,e^{-c_0(\log X)^{1/4}})\). A candidate is bad only if its interval of length \(c\Delta\) contains no good integer starting point. Hence at most \(O((X/\Delta)\log X\,e^{-c_0(\log X)^{1/4}})\) candidates are bad. Their total first normalized odds, with the extra factor \(u^s\), is \(o(1)\) over all shells: each candidate carries \(O(rXr)=O(\Delta/X)\), and there are \(O(t)\) shells, with \(\log X\asymp t\). No randomization of the first primes is asserted.

For each good candidate, counts near its actual real origin follow from the neighboring good integer. Moving the origin by \(O(\Delta+1)\) changes counts by at most \(O(\Delta+1)\), which is \(o(X^{0.267}/\log X)\). If the second residual is \(r''\), use the band \(v=\log(1/r'')/\log(1/r')\in[1.021,1.730]\). Its inverse endpoints are at distances of orders \((x')^{2-v}\) from \(x'\), safely within the grid range. Partition \(r''\) into geometric shells of fixed ratio \(1+\eta\), with the length-grid ratio chosen \(1+o_\eta(\eta)\); the good cumulative prime counts at neighboring grid points bracket each shell count. Endpoint errors are a small fraction of each shell width, and the summand weights vary by \(1+O(\eta)\). As \(\eta\) is made small, the normalized second moment is as close as desired from below to \(\int_{1.021}^{1.730}v^s\,dv\), uniformly for good candidates. Thus taking coefficient \(0.98\) is valid. This is the extra information missing from a direct invocation of an almost-all theorem on a discrete sampling of origins.

## 2. The two-step moment and safe terminal switch

For \(s=3.045\), use two kinds of moves:
* a one-step move in \([1.153,1.433]\) at coefficient \(0.999\) or \([1.434,1.474]\) at coefficient \(0.088\), using [Guth–Maynard](https://arxiv.org/abs/2405.20552) and [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31);
* a two-step move through a good shallow landing, followed by the second band above.

The normalized weight \((r/r'')\) telescopes along each pair and the trial factor \((t''/t)^s\) multiplies as \(u^sv^s\). The valid lower moment is therefore
\[
 \begin{split}
 &0.999\int_{1.153}^{1.433}u^s\,du+
 0.088\int_{1.434}^{1.474}u^s\,du\\
 &\qquad +0.998\cdot0.98
 \left(\int_{1.001}^{1.152}u^s\,du\right)
 \left(\int_{1.021}^{1.730}v^s\,dv\right)>1.001.
 \end{split}
\]
Here the \(0.998\) absorbs the \(o(1)\) discarded first mass and the kernel approximation. The moves are uniquely parsed by their first landing band, which also ensures disjoint terminal prescribed packets. The rational certificate below verifies the strict inequality.

To avoid asking for impossibly short terminal prime intervals, let \(T=\log(1/h)\) and use the two-step bonus only while \(t<T/4\). A move crossing this boundary ends with \(T/4\le t< T/2\), since \(1.152\cdot1.730<2\). At such a residual the previous **published uniform** one-step argument gives continuation odds \(\gg h/(rT)\): in its terminal construction the trial weight is \(h t^{s_{\rm old}}/(rT^{s_{\rm old}+1})\), and \(t/T\ge1/4\). This dominates a constant times the new trial weight \(h t^{3.045}/(rT^{4.045})\). Induction backwards through the earlier two-step renewal proves the new bound on packet odds. The finite initial packets and the Mertens cost \(T^{-1}\) of excluding unused primes through the common cutoff are as in the earlier pointwise proof. Thus the final log exponent is \(5.045\), not a claim using the almost-all estimate right up to the terminal prime.

## Exact moment replay

Expand \(u^{3.045}=(1+x)^4(1+x)^{-0.955}\), \(x=u-1\). The degree-23 binomial truncation of the second factor is a pointwise lower bound on \(0\le x\le0.730\); alternating term magnitudes decrease. Integrating the resulting polynomials gives a rational lower bound exceeding \(1.001883\) for the displayed moment.

~~~js
const D=1000000n;
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){let g=gcd(a,b);return [a/g,b/g];}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>[-x[0],x[1]];
const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);
const pw=(x,k)=>Q(x[0]**k,x[1]**k);
const cn=[1n,4n,6n,4n,1n];
const aa=[[1153000n,1433000n,999000n],[1434000n,1474000n,88000n]];
const bb=[[1001000n,1152000n,998000n]];
const cc=[[1021000n,1730000n,980000n]];
// Certify separate pieces using the same Taylor polynomial without asserting each exceeds one.
function value(d,m){
 let total=Q(0n);
 for(let [a,b,w] of m){
  let lo=Q(a-D,D),hi=Q(b-D,D),v=Q(0n),coef=Q(1n);
  for(let j=0n;j<=23n;j++){
   for(let k=0n;k<=4n;k++){
    const e=j+k+1n;
    v=add(v,mul(mul(coef,Q(cn[Number(k)],e)),add(pw(hi,e),neg(pw(lo,e)))));
   }
   coef=mul(coef,Q(-(d+1000n*j),1000n*(j+1n)));
  }
  total=add(total,mul(v,Q(w,D)));
 }
 return total;
}
const [X,Y]=add(value(955n,aa),mul(value(955n,bb),value(955n,cc)));
if(X*1000n<=Y*1001n)throw Error("moment");
~~~

## Addendum: adapt the second window to the first landing (exponent 4.53)

**The same published inputs in fact give \(\mu(I)\gg h/(\log(1/h))^{4.53}\).**
Instead of a single rectangular two-step band, use a short fixed partition in \(u\). For a first-step cell \([a,b]\), let the second band end at \(v_{\max}\). The proof in §1 works in this cell as long as
\[
                  v_{\max}<28/15,\qquad b\,v_{\max}<2 .
\]
The first inequality is the almost-all short-window threshold. The second ensures \(2-2/b<2-v_{\max}\): the spacing exponent in the first sampled origins is strictly smaller than the exponent for the shortest count used in the second band. Choose the lower grid length exponent strictly between \(\max(2/15,2-2/b)\) and \(2-v_{\max}\). This replaces the fixed \(0.267\) used above. The largest grid length can be taken with exponent \(0.9895\), since the new second band starts at \(1.011\). The comparison argument on each dyadic shell is otherwise unchanged, and only finitely many cells are used. In particular the first and second coefficients can be any fixed \(<1\) on these cells, by making the geometric grid fine enough; use \(0.9999\) and \(0.999\) here.

Partition \([1.001,1.298]\) into 99 cells of width \(0.003\). For each right endpoint \(b\) take \(v_{\max}\) as \(2/b\) rounded down to the nearest \(0.0001\), then reduced by \(0.001\) and capped at \(1.865\). These satisfy both strict inequalities. Use one-step intervals \([1.298,1.433]\) and \([1.434,1.474]\), with coefficients \(0.9999\) and \(0.0899\). At the shared endpoint of cells take half-open conventions (or discard a vanishingly thin neighborhood); the positive certificate has slack. For \(s=2.53\) the exact total weighted moment is greater than \(1.000820\), as checked below. All the adaptive products \(b v_{\max}\) are below 2, so the same \(T/4\) cutoff safely switches back to the uniform terminal construction. The result keeps both terminal logarithms; the improvement is entirely from using deeper second landings where the sampled spacing allows it.

~~~js
const D=10000n;
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){let g=gcd(a,b);return [a/g,b/g];}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>[-x[0],x[1]];
const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);
const pw=(x,k)=>Q(x[0]**k,x[1]**k);
const cn=[1n,3n,3n,1n];
function moment(a,b){
 let lo=Q(a-D,D),hi=Q(b-D,D),v=Q(0n),coef=Q(1n);
 for(let j=0n;j<=23n;j++){
  for(let k=0n;k<=3n;k++){
   const e=j+k+1n;
   v=add(v,mul(mul(coef,Q(cn[Number(k)],e)),add(pw(hi,e),neg(pw(lo,e)))));
  }
  coef=mul(coef,Q(-(470n+1000n*j),1000n*(j+1n)));
 }
 return v;
}
let F=Q(0n);
for(let a=10010n;a<12980n;a+=30n){
 const b=a+30n,v0=(2n*D*D)/b-10n,v=v0<18650n?v0:18650n;
 F=add(F,mul(moment(a,b),moment(10110n,v)));
}
F=mul(F,Q(9999n*999n,D*1000n));
F=add(F,mul(Q(9999n,D),moment(12980n,14330n)));
F=add(F,mul(Q(899n,D),moment(14340n,14740n)));
if(F[0]*1000000n<=F[1]*1000820n)throw Error("moment");
~~~
