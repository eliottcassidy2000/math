# Finite rational certificates for lazy-walk threshold rounding

The [two-correction expansion and Lambert inverse](https://github.com/eliottcassidy2000/math/blob/f7a010c12cf5a9fbd3f65f25c46919f4d365399a/research/shannon-gold32-lazy-walk-threshold-two-corrections-lambert-inverse.md) leave an uncertainty interval near integer ties. Here is an exact sign test using a few rational beta moments. It supplies certified enclosures directly, with no floating evaluation of moments or Lambert W.

For odd n, put r=2q−1 in (0,1), u=1/(1+r), v=r/(1+r). Using the two endpoint integrals in the linked proof and the exact beta ratio, the threshold equation is

    (2n+3)(1+r)r^(n+1/2) = P/Q,

where P=E[(1−uY)^−1/2] with Y distributed Beta(3/2,n+1), and Q=E[(1−vZ)^1/2] with Z distributed Beta(1/2,n+1). At order K, write P_K as the sum of its first K+1 terms, last term indexed K; for Q write Q_K=1 minus its first K nonconstant absolute terms. Let a and b be the first omitted absolute terms respectively. Then

    P_K ≤ P ≤ P_K + a/(1−u),
    Q_K − b/(1−v) ≤ Q ≤ Q_K.

All nonconstant terms have a fixed sign on their respective side. Successive absolute terms have ratios at most u or v, respectively, by the binomial coefficients and beta moment recurrence. This proves the one-sided tail bounds. For r rational, all bounds are rational. Compare the square of the left side to the square of the interval for P/Q. If it lies outside, its sign is certified. Increasing K narrows the test to any nonzero difference. Every application uses a positive lower bound for Q before forming the upper ratio.

On any compact r-interval inside (0,1), fixed K gives ratio width O_K(n^(−K−1)). At thresholds with r→1, the same uniform statement applies on [1/2,1]. The logarithmic derivative of the left side is (n+1/2)/r+1/(1+r), while that of P/Q is bounded uniformly there by differentiation under the expectation. Near the root, the resulting width in r is O_K(n^(−K−2)). That is separate from any asymptotic expansion in log(n)/n.

For n=101, four retained nonconstant terms certify 0.9427654857661 < r_n < 0.9427654857704. For n=1001, they certify 0.9917546842596 < r_n < 0.9917546842597. The latter width is one unit of the replay grid. This concerns the abstract comparison model only.

```js
const actual=(()=>{
const gcd=(n,d)=>{for(;d;){const t=n%d;n=d;d=t;}return n<0n?-n:n;};
const f=(n,d=1n)=>{const g=gcd(n,d);return [n/g,d/g];};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]);
const one=f(1n);
function sign(n,U,V,K){
 const u=f(V,U+V),v=f(U,U+V);let P=one,Q=one,A=one,B=one;
 for(let i=1n;i<=BigInt(K+1);i++){
  A=mul(mul(A,u),f((2n*i-1n)*(2n*i+1n),2n*i*(2n*n+2n*i+3n)));
  B=mul(mul(B,v),f((i===1n?1n:2n*i-3n)*(2n*i-1n),2n*i*(2n*n+2n*i+1n)));
  if(i<=BigInt(K)){P=add(P,A);Q=sub(Q,B);}
 }
 const qlo=sub(Q,div(B,sub(one,v)));
 const plo=P,phi=add(P,div(A,sub(one,u)));
 const lo=div(plo,Q);
 const hi=qlo[0]>0n?div(phi,qlo):null;
 const L=(2n*n+3n)**2n*U**(2n*n+1n)*(U+V)**2n,R=V**(2n*n+3n);
 const cmp=z=>L*z[1]**2n-R*z[0]**2n;
 return cmp(lo)<0n?1:hi&&cmp(hi)>0n?-1:0;
}
const V=10n**13n;
function bracket(n,K){
 function seek(want){
  let l=V/2n,h=V;
  while(h-l>1n){
   const m=(h+l)/2n,t=sign(n,m,V,K);
   if(want===1?t===1:t!==-1)l=m;else h=m;
  }
  return want===1?l:h;
 }
 return [seek(1),seek(-1)];
}
return [101n,1001n].map(n=>[0,1,2,3,4].map(k=>bracket(n,k).map(String)));
})();
if(JSON.stringify(actual)!=="[[[\"9427197821301\",\"9428118419333\"],[\"9427651445429\",\"9427658357084\"],[\"9427654810528\",\"9427654905731\"],[\"9427654856791\",\"9427654858584\"],[\"9427654857661\",\"9427654857704\"]],[[\"9917541896446\",\"9917551800798\"],[\"9917546838882\",\"9917546846326\"],[\"9917546842590\",\"9917546842602\"],[\"9917546842595\",\"9917546842597\"],[\"9917546842596\",\"9917546842597\"]]]")throw Error("bracket");
```
