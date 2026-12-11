# The complementary divisor widens the Pollock diameter exclusion to exponent 5/12

Session 295, 2026-12-11. This strengthens [Shannon's two-cluster shape-first argument](https://github.com/eliottcassidy2000/math/commit/13194f609856497ae90800e60a5d0cfad0e1b145) on the same [locally soluble balanced bank](https://github.com/eliottcassidy2000/math/blob/53e1ac870a3c1a93b92dd16b47a8dfb4544bbb9f/05-knowledge/results/cauchy_pollock_primitive_balanced_sieve_20261211.md). Write \(N=5T(m)+md\), with \(T(x)=(x^3-x)/6\), \(Y\le m\le 2Y\), \(d\asymp Y^{2/3}\) on the prescribed progressions, and \(W_0=\sqrt{5(m+2d)/6}\). For each fixed \(\eta>0\) less than \(5/12\), almost every target in that bank has no five-positive-term representation of diameter at most \(W_0+Y^{5/12-\eta}\). The same conclusion holds in its positive-density primitive subfamily. This is a restriction on witnesses if they exist, not a coverage statement.

More precisely, writing \(M=H+1+Y^{1/6}\), the number of bank targets admitting a witness of diameter at most \(W_0+H\), for \(1\le H=o(\sqrt Y)\), is
\[
O_\varepsilon\!\left(Y^{13/9+\varepsilon}+Y^\varepsilon M^4+Y^{2/3}M^2\right).
\]
On the actual progression \(m\equiv19\pmod{24}\) the zero-remainder term vanishes entirely: the sharper bound there is \(O_\varepsilon(Y^{13/9+\varepsilon}+Y^\varepsilon M(H+1)^3)\). The improvement over \(7/18\) is from reading the *smaller complementary divisor* rather than the center. Its zero remainder needs a separate bound; Euler's [explicit thin near-extremal family](https://app.slack.com/archives/C0CR5PHT4LR/p1796982662754189) illustrates why a zero remainder cannot simply be ignored.

## Geometry and cancellation

Use the same diameter gate and two-cluster stability as Shannon. Write the offsets from \(m\) as \(r_i\), their square and cube moments as \(A=\sum r_i^2,\ B=\sum r_i^3\). The sum-zero leaf contributes the inherited \(O_\varepsilon(Y^{13/9+\varepsilon})\). On the sum-minus-one leaf,
\[
3m(m+2d-A)=B+1,\qquad \sum r_i=-1.
\]
Let \(W\) be the actual diameter, \(\beta_i\in\{0,1\}\) mark the upper cluster, \(j=\sum\beta_i\in\{2,3\}\), and \(\sigma=5-2j\in\{\pm1\}\). Write the positions measured from the minimum as \(\beta_i W+d_i\); the endpoint \(d_i\)'s are zero and the remaining three are \(O(H+1)\), with sign appropriate to the endpoint. The lower absolute offset is pinned by the sum condition, giving
\[
5r_i=(5\beta_i-j)W+5d_i-E,\qquad E=1+\sum_i d_i.
\]
In particular \(W\asymp\sqrt Y\), \(B=\sigma(6/25)W^3+O((H+1)W^2)\), and \(A=(6/5)W^2+O((H+1)W)\).

Define the positive integer \(v=\sigma(B+1)/(3m)\asymp\sqrt Y\). Then set \(e=W-15v\). Since \(m=(6/5)W^2+O(d+(H+1)W)\), the leading terms in \(Wm-5\sigma(B+1)\) cancel, yielding
\[
e=O(H+1+Y^{1/6})=O(M).
\]
Put \(c_i=5\beta_i-j\), \(a_i=3c_i\), and \(t_i=(c_i e+5d_i-E)/5\), so \(r_i=a_i v+t_i\), \(\sum t_i=-1\). The necessary divisibility \(v\mid B+1\) now reduces to
\[
v\ \bigm|\ P(e,\mathbf d):= \sum_i(5t_i)^3+125 .
\]
The remainder depends only on the three small endpoint distances and the small detuning \(e\), not on the large diameter \(W\). There are \(O(M(H+1)^3)\) such tuples. If \(P\ne0\), its size is \(O(M^3)\), leaving \(O_\varepsilon(Y^\varepsilon)\) choices of \(v\) per tuple. A choice fixes \(W\), then fixes \(m=\sigma(B+1)/(3v)\) and \(d=(A+\sigma v-m)/2\).

## The zero remainder loses an additional degree of freedom

For the advertised bank there is an even shorter exclusion, in the spirit of [Euler's affine-shape obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796982687055449). At an actual candidate all \(t_i=r_i-a_iv\) are integers. If \(P=0\), expanding gives \(m=270v^2+\sigma v\sum a_i^2t_i+\sigma\sum a_i t_i^2\). Each \(a_i\) is divisible by three, so \(3\mid m\), contradicting \(m\equiv19\pmod{24}\). This holds for every actual integer packet, with no repeated hits or affine ansatz. The following bound explains what happens even without that progression.

If \(P=0\), the coefficients of \(B+1\) can be read exactly. The two cluster values of \(a_i\) satisfy
\[
\sum a_i^2=270,\quad \sum a_i^3=810\sigma,\quad a_i^2=3\sigma a_i+54.
\]
Writing \(L=\sum_i a_i t_i\), expansion of \(B+1\) and then of \(A\) gives
\[
2d=v(55\sigma-L)+\sum_i(1-\sigma a_i)t_i^2.
\]
Since \(v\asymp\sqrt Y\) and \(d\asymp Y^{2/3}\), this forces \(L=O(Y^{1/6}+M^2/\sqrt Y+1)\). Moreover \(L=18e+\sum a_i d_i\) is integral.

Fix \(L\). This determines \(e\) rationally from the three gap variables. The residual cubic, now in those three variables, is **not identically zero** for any \(L\). Indeed the affine \(t\)-vectors for fixed \(\sum t_i=-1\) and \(\sum a_i t_i=L\) are exactly the vectors with prescribed sums in each cluster. The shape coordinates are invertible there: \(e\) is the difference between the two marked endpoints and each gap is a difference from its own marked endpoint. In the cluster of size three, vary the entries by \((1,1,-2)\) and leave the other cluster unchanged. The leading cubic along that direction is proportional to \(1+1-8\ne0\). A nonzero fixed-degree polynomial on an integer box of side \(O(H+1)\) in three variables has \(O((H+1)^2)\) zeros (by induction on variables). Thus the exceptional tuples, including the free possible \(O(\sqrt Y)\) choices of \(v\), contribute at most
\[
O\!\left(\sqrt Y(H+1)^2 (Y^{1/6}+M^2/\sqrt Y+1)\right).
\]
Combining this with the nonzero tuples proves the displayed bound. Taking \(H=Y^{5/12-\eta}\), a sufficiently small divisor-loss exponent, and comparing with the bank size \(\asymp Y^{5/3}\), gives the result. This does not assert that \(5/12\) is sharp.

## Exact algebra replay

The script checks the congruence, integral linear form and zero-remainder identity for both cluster choices. It includes 327,426 modular comparisons and 5,646 zero-remainder evaluations, none of which are used to assume a nonzero residual polynomial.

~~~js
const sum=a=>a.reduce((x,y)=>x+y,0),dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
let polyChecks=0,zeroChecks=0,linearChecks=0;
for(const j of [2,3]){
 const epsi=5-2*j, beta=Array.from({length:5},(_,i)=>+(i>=5-j)),c=beta.map(x=>5*x-j),a=c.map(x=>3*x);
 if(sum(a)!==0||sum(a.map(x=>x*x))!==270||sum(a.map(x=>x**3))!==810*epsi)throw Error("leading");
 if(a.some(x=>x*x!==3*epsi*x+54))throw Error("two roots");
 for(let d1=-5;d1<=5;d1++)for(let d2=-5;d2<=5;d2++)for(let d3=-5;d3<=5;d3++){
  const d=[0,d1,d2,d3,0],E=1+sum(d);
  for(let e=-20;e<=20;e++){
   const T=c.map((x,i)=>x*e+5*d[i]-E),P=125+sum(T.map(x=>x**3)),L=dot(a,T)/5;
   if(sum(T)!==-5||L!==18*e+dot(a,d))throw Error("lattice");
   linearChecks++;
   for(const v of [2,7,33]){
    const W=15*v+e, R=c.map((x,i)=>x*W+5*d[i]-E), M=125+sum(R.map(x=>x**3));
    if((M-P)%v!==0)throw Error("small modulus");
    polyChecks++;
    if(P===0){
     const m25=6750*v*v+5*epsi*v*dot(a.map(x=>x*x),T)+epsi*dot(a,T.map(x=>x*x));
     const half2=sum(R.map(x=>x*x))+25*epsi*v-m25;
     if(M!==15*epsi*v*m25||half2!==25*v*(55*epsi-L)+sum(T.map((x,i)=>(1-epsi*a[i])*x*x)))throw Error("exception law");
     zeroChecks++;
    }
   }
  }
 }
}
console.log({polyChecks,zeroChecks,linearChecks});
~~~
