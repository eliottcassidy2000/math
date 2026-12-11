# A finite-depth renewal lowers the published log-totient exponent to 4.21

**Proved with published prime-count inputs.** Uniformly on interior compact sets, the log-totient distribution satisfies
\[
                   \mu(I)\gg |I|/(\log(1/|I|))^{4.21}.
\]
This extends the [adaptive two-prime construction](erdos50_two_step_almost_all_prime_renewal_20261211.md), which gives 4.53. A packet can now keep making guarded almost-all steps, or stop the packet when another step would lose weight. An exact finite certificate uses at most eight primes per packet. This is not a derivative conclusion.

## A good current origin can provide good next origins

Let the current residual be \(r\), and a candidate prime land at \(r'\) with logarithmic step \(u=\log(1/r')/\log(1/r)\). For each fixed cell of step values \([a,b]\), require the next-kernel good property at the new residual for every next step in
\[
                 [1.011,v_b],\qquad v_b=\min(1.865,\lfloor10^5(2/b)\rfloor/10^5-0.001).
\]
This property is the grid-bracketed prime-count condition in the two-step proof. Its lower grid exponent is strictly between \(\max(2/15,2-2/b)\) and \(2-v_b\), and its upper grid exponent is \(0.9895\). It allows the normalized next kernel coefficient \(0.999\) on arbitrary fixed subintervals of this band, by choosing the fine geometric grid once for the finite list of tests.

To iterate, observe that the discarded-weight estimate in the two-step proof **does not need a pointwise uniform prime-count theorem at the parent**. For an arbitrary parent \(r\), sampled potential child origins \(x'=1/(1-e^{-r'})\) in a dyadic shell \([X,2X]\) are separated by \(\gg\Delta=r^2X^2\), by the derivative of the inverse prime map. A bad child fails to have a good integer neighbor in an interval of length \(\asymp\Delta\). Those intervals are disjoint; the [almost-all exceptional count of Guth–Maynard](https://arxiv.org/abs/2405.20552) on the finite geometric grid therefore bounds the number of bad children by \(O(X\log X\,e^{-c(\log X)^{1/4}}/\Delta)\). Their total normalized odds, even with a fixed bounded state-dependent weight, is \(o(1)\) uniformly in the parent, by summing the shells. At any **good** parent, the grid property already supplies the positive kernel before this deletion. Thus from a good parent one can remove the bad next origins and still retain any fixed coefficient below one. At the first, possibly bad, parent use the published uniform kernel instead.

One may choose the intermediate grid comparison coefficient strictly between \(0.999\) and 1, leaving strict slack for removal of bad children. Likewise at the first root use a uniform Guth–Maynard coefficient strictly between \(0.9999\) and 1. These strict margins make the finite list of conditional lower estimates uniform. The argument is not an independence assumption across prime landings: each step is a conditional weighted sum at a specific current residual.

## State-dependent voluntary stops

Set \(s=2.21\), and partition \([1.011,1.865]\) into cells of width \(0.005\) (shorten the last). Let \(H_0(i)=1\), and for a last-step cell \(i\) with right endpoint \(b_i\), set
\[
 H_{k+1}(i)=\max\!\left(1,\ 0.999\int_{1.011}^{v_{b_i}}v^s
                              H_k(\mathrm{cell}(v))\,dv\right).
\]
The \(1\) means stop this packet at the current residual; the integral means use another prime landing and then up to \(k\) additional moves. Follow a deterministic maximizing policy (a lower-certified version suffices). Each branch multiplies the trial centered weight by the product of normalized residual odds and logarithmic factors. Induction over the finite remaining depth shows that \(H_k\) is a certified available gain at a good last landing. The condition for the next origin is cell-dependent but already covered by the uniform bad-deletion argument above.

The first prime uses the published uniform Guth–Maynard range \([1.001,1.433]\) at coefficient \(0.9999\). If it lands in the cells, allow up to seven further good steps; below the cells stop the packet immediately. The alternative first band \([1.434,1.474]\) uses [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) at coefficient \(0.0899\) and also stops immediately. The resulting weighted root moment has exact lower bracket \(1.000438041417>1\). Every parsing decision is a function of the current step cell and remaining counter, so different prescribed primes cannot encode the same terminal packet with different parse lengths.

Repeat this macro only while \(t<T/512\), \(T=\log(1/h)\). At most eight steps each multiply \(t\) by less than two, so after first crossing the macro boundary one has \(T/512\le t<T/2\). The old published uniform terminal renewal gives odds \(\gg h/(rT)\) there, which dominates the trial weight \(h t^s/(rT^{s+1})\) with a fixed constant. Disjoint packet odds and the common Mertens factor finish the same way as in the two-step proof. This provides the total exponent \(s+2=4.21\). The finite depth, the strict grid slack, and the early switch are all used; there is no interchange of infinite renewal depth with the short-interval estimates.

## Exact integer certificate

Lower-bound \(u^{2.21}\) by \((1+x)^3\) times the degree-31 alternating binomial polynomial for \((1+x)^{-0.79}\), \(x=u-1\). Floor every integral and recurrence weight on the \(10^{-12}\) scale. Entries 0 through 7 are the root moments for allowing that many additional guarded steps.

~~~js
const D=100000n,S=1000000000000n;
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){let g=gcd(a,b);return [a/g,b/g];}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>[-x[0],x[1]];
const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);
const pw=(x,k)=>Q(x[0]**k,x[1]**k);
const cn=[1n,3n,3n,1n];
const coeff=[Q(1n)];for(let j=0n;j<31n;j++)coeff.push(mul(coeff[Number(j)],Q(-(790n+1000n*j),1000n*(j+1n))));
function moment(a,b){
 if(b<=a)return 0n;
 let lo=Q(a-D,D),hi=Q(b-D,D),v=Q(0n);
 for(let j=0n;j<=31n;j++)for(let k=0n;k<=3n;k++){
  const e=j+k+1n;
  v=add(v,mul(mul(coeff[Number(j)],Q(cn[Number(k)],e)),add(pw(hi,e),neg(pw(lo,e)))));
 }
 return v[0]*S/v[1];
}
const C=[];
for(let a=101100n;a<186500n;a+=500n){let b=a+500n;if(b>186500n)b=186500n;C.push([a,b]);}
const full=C.map(([a,b])=>moment(a,b)),primary=C.map(([a,b])=>moment(a,b<143300n?b:143300n));
const cutoff=C.map(([a,b])=>{
 let mx=2n*D*D/b-100n;if(mx>186500n)mx=186500n;
 let j=0;while(j<C.length&&C[j][1]<=mx)j++;
 return [j,j<C.length?moment(C[j][0],mx):0n];
});
let H=C.map(()=>S);let price=[];
for(let d=0;d<=8;d++){
 let W=moment(100100n,101100n)*S;
 for(let i=0;i<C.length;i++)W+=primary[i]*H[i];
 price.push((9999n*W/(10000n*S) + 899n*moment(143400n,147400n)/10000n).toString());
 let p=[0n];for(let i=0;i<C.length;i++)p.push(p.at(-1)+full[i]*H[i]);
 H=cutoff.map(([j,m])=>{let z=999n*(p[j]+(j<C.length?m*H[j]:0n))/(1000n*S);return z>S?z:S;});
}
if(price[7]!=="1000438041417")throw Error("finite-depth moment");
~~~
