# Erdős #50: the whole short-prime density staircase improves the renewal bound

**Proved with published prime-count estimates:** uniformly for intervals \(I\) inside a compact subinterval of \((0,\infty)\), writing \(h=|I|\), the log-totient measure satisfies
\[
                         \mu(I)\gg h/(\log(1/h))^{5.887}.
\]
With the full table in [Runbo Li's preprint, Theorem 2](https://arxiv.org/abs/2308.04458), the exponent is **5.758**. These improve the [two-band certificates](erdos50_mixed_short_interval_kernel_20261211.md) of 5.92 and 5.83, respectively. This is an interval lower bound, not a derivative conclusion.

## Keep all usable landing depths

In the residual renewal put \(t=\log(1/r)\) and \(u=\log(1/r')/t\). A lower prime-count coefficient \(c\) valid in windows of length \(x^{\theta+\varepsilon}\) yields kernel coefficient arbitrarily close to \(c\) throughout fixed compact landing bands inside \(1<u<2-\theta\). Indeed for \(x\sim1/r\), a short prime tile changes \(r'\) by \(O(r^{2-\theta-\varepsilon})\), negligible in such a band. Tiling as in the previous note gives the normalized lower moment \(\int c u^s\,du\) for the renewal trial weight \(h t^s/[r(\log(1/h))^{s+1}]\).

The published inputs are [Guth–Maynard Corollary 1.3](https://arxiv.org/abs/2405.20552) with density one for \(\theta>17/30\), and [Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) with coefficient \(0.09\) at \(\theta=0.525\). The Li option instead uses every lower-count entry, for \(\theta=0.525,0.524,\ldots,0.520\), with coefficients \(0.249,0.209,0.169,0.134,0.075,0.004\). Each band ends just short of its own threshold; do not apply the larger coefficient past the end of its justified interval.

The continuous limiting benchmark for this particular renewal scheme is the root \(s\) of \(\int c(u)u^s\,du=1\), with the staircase endpoints \(43/30,1.475\) (published) or \(43/30,1.475,1.476,\ldots,1.480\) (preprint), starting at 1. Its open exponent \(s+2\) is about \(5.88687\) or \(5.75726\). Every exponent strictly above the corresponding root is valid by taking fixed, disjoint bands with small slack. This assertion is about the family of renewal certificates, not a lower limit on what the distribution actually does.

The concrete rational bands below have strict moments \(>1.000021\) and \(>1.000160\) at \(s=3.887\) and \(3.758\). The terminal selection and Mertens factor are unchanged: stop at residual \(h^{1/\beta}\), where \(\beta\) is the highest band endpoint, fill the terminal inverse prime interval using the deepest available short-prime bound, and sum the disjoint prescribed packets. Terminal selection costs one logarithm and the common finite-prime exclusion costs the other. In the preprint case the near-\(1.480\) end needs only the weakest positive count there, not density \(0.249\).

## Exact moment certificate

Let \(x=u-1\). For \(0\le x\le0.48\), write \(u^s=(1+x)^4(1+x)^{-\delta}\), where \(\delta=4-s>0\). Truncating the alternating binomial series after degree 15 gives a pointwise lower bound: successive absolute terms decrease. Integrate this polynomial exactly over the following rational bands. No numerical evaluation of a fractional power is used in the certificate.

~~~js
const D=1000000n;
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){let g=gcd(a,b);return [a/g,b/g];}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>[-x[0],x[1]];
const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);
const pw=(x,k)=>Q(x[0]**k,x[1]**k);
const cn=[1n,4n,6n,4n,1n];
const G=[1000001n,1433332n,999999n];
const B=[G,[1433334n,1474999n,89999n]];
const L=[G,[1433334n,1474999n,248999n],[1475001n,1475999n,208999n],
 [1476001n,1476999n,168999n],[1477001n,1477999n,133999n],
 [1478001n,1478999n,74999n],[1479001n,1479999n,3999n]];
function cert(d,m){
 let total=Q(0n);
 for(let [a,b,w] of m){
  let lo=Q(a-D,D),hi=Q(b-D,D),v=Q(0n),coef=Q(1n);
  for(let j=0n;j<=15n;j++){
   for(let k=0n;k<=4n;k++){
    const e=j+k+1n;
    v=add(v,mul(mul(coef,Q(cn[Number(k)],e)),add(pw(hi,e),neg(pw(lo,e)))));
   }
   coef=mul(coef,Q(-(d+1000n*j),1000n*(j+1n)));
  }
  total=add(total,mul(v,Q(w,D)));
 }
 const [x,y]=total;
 if(x<=y)throw Error("no strict moment");
 return x*D/y;
}
if(cert(113n,B)<1000021n||cert(242n,L)<1000160n)throw Error("moment");
~~~
