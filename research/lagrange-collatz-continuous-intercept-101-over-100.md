# The continuous Collatz envelope has the exact exponent at intercept 101/100

This tightens the upper side of the continuous threshold from [21/20](https://github.com/eliottcassidy2000/math/blob/a95c1d52c5c09698a646d68eb0a8dc1f0b4098ba/research/collatz-exact-envelope-intercept-twenty-one-twentieths.md) to **101/100**, using the same marked-boundary/analytic-tail architecture with a different seam. It is a uniform statement for real comparison heights, not the integer representative result at intercept zero.

Let b=101/100, a=164/125, q=log(log 2 / log(3/2))/log 3 and ρ=((1/2)^q+(3/2)^q)/2. As in the cited proof, a scalar W=max((1+1/λ)A,A+B/b) is dominated by the maps W↦W/2 and W↦3W/2+1/(2b), and W≤1 certifies descent from n>λK+b. On W>64 set V(W)=(W−a)^q. On 1<W≤64 use the positive monotone rational table below, and set V=0 on W≤1.

**Beyond 128.** Both children use the power tail. Under the q-tilt, the odd weight is α=log 2/log 3. With Z=W−a, weighted concavity gives
```
P V(W) ≤ ρ · (Z + a(4α/3−1)+α/(3b))^q ≤ ρ V(W).
```
The second inequality uses α<63094/100000, which gives 3ab>(4ab+1)α even at that rational upper endpoint. Thus no finite-height sampling is being extended to infinity by assumption.

**Up to 128.** The 64,512 low intervals and 65,536 seam intervals have width 1/1024. Use right endpoints for child values and left endpoints for parent lower bounds, respecting the monotone table and the seam. All integer inequalities certify a stronger bound 0.9659065<ρ. Equality at the kill boundary is assigned to the killed zone. The power table is enclosed by range-reduced log and exp series and a 10⁻⁸ outward allowance, followed by exact integer comparisons. To check the allowance: the reduced logarithm uses |z|≤1/3 with tail at most 2(1/3)^49/[49(1−1/9)], and the reduced exponential uses |x|≤1/2 with tail at most 2(1/2)^25/25!. Allowing 2⁻⁵⁰ relative error for each binary64 elementary operation, the absolute error in each reduced series is <10⁻¹² by summing its term errors and the geometric tails. Range reduction uses exact powers of two. Here log powers need at most eight doublings of the log unit (eight times log 2), exponent arguments have magnitude <3, and at most three squarings are needed. The error bounds propagated through the positive log ratios and these series yield <10⁻¹⁰ for α and ρ and <10⁻⁸ for the powers. Integer input products in the endpoint formulas are exactly represented. Float iteration proposes the finite table; only its monotonicity and integer slack matter for acceptance.

The positive potential is bounded away from zero on live states, so iteration bounds survival by C(λ)ρ^t. The standard word-rotation lower bound uses prefixes whose slope never drops below one and gives the reverse exponential inequality. This proves the exact rate. Together with the [strict endpoint criterion](https://github.com/eliottcassidy2000/math/blob/73068640da8c42afb744b78873225bd263fefe76/research/gauss-collatz-continuous-intercept-obstruction-thirty-three-sixty-fourths.md) it gives a smaller upper bound for the critical intercept, not its exact value.

```js
const D=1024,R=64,N=(R-1)*D,S=10**9,r=.96590625;
function log(x){
 let k=0;while(x>=2){x/=2;k++;}while(x<1){x*=2;k--;}
 const f=z=>{let a=z,s=0;for(let j=1;j<48;j+=2){s+=a/j;a*=z*z;}return 2*s;};
 return k*f(1/3)+f((x-1)/(x+1));
}
function exp(x){let k=0;while(Math.abs(x)>.5){x/=2;k++;}let a=1,s=1;for(let i=1;i<=24;i++){a*=x/i;s+=a;}while(k--)s*=s;return s;}
const q=log(log(2)/log(1.5))/log(3);
const alpha=log(2)/log(3), rho=(exp(q*log(.5))+exp(q*log(1.5)))/2;
if (!(alpha+1e-10<.63094 && rho-1e-10>.9659065 && 3n*164n*101n*100000n > 63094n*(4n*164n*101n+12500n))) throw Error('constants');
function id(n,d){if(n<=d)return -1;if(n>R*d)return N;return Math.ceil((n-d)*D/d)-1;}
function high(n,d,up){
 const z=(125*n-164*d)/(125*d); // a=164/125
 const v=exp(q*log(z));
 return up?Math.ceil(S*(v+1e-8)):Math.floor(S*(v-1e-8));
}
const E=new Int32Array(N),O=E.slice(),V=new Float64Array(N),U=V.slice();
for(let i=0;i<N;i++){
 let n=D+i+1,on=303*n+100*D,od=202*D;
 E[i]=id(n,2*D);O[i]=id(on,od);
 if(O[i]===N)U[i]=high(on,od,true);
}
for(let t=0;t<6000;t++){
 let change=0;
 for(let i=0;i<N;i++){let e=E[i],o=O[i],z=((e<0?0:V[e])+(o===N?U[i]:V[o]))/(2*r);change=Math.max(change,Math.abs(z-V[i]));V[i]=z;}
 if(change<.0001)break;
}
const W=Array.from(V,Math.ceil);let minLow=Infinity,minMid=Infinity;
const den=BigInt(10000000),rat=BigInt(9659065);
if(W[N-1]>high(R,1,false))throw Error("seam");
function slack(parent,children){return 2n*rat*BigInt(parent)-den*BigInt(children);}
for(let i=0;i<N;i++){
 const e=E[i],o=O[i],z=(e<0?0:W[e])+(o===N?U[i]:W[o]);
 if(W[i]<=0||(i&&W[i-1]>W[i]))throw Error("monotone");
 const d=slack(W[i],z);if(d<0n)throw Error("low "+i);minLow=Math.min(minLow,Number(d));
}
for(let i=R*D;i<2*R*D;i++){
 let n=i+1,e=id(n,2*D),z=W[e]+high(303*n+100*D,202*D,true),d=slack(high(i,D,false),z);
 if(d<0n)throw Error("transition "+i);minMid=Math.min(minMid,Number(d));
}
console.log({minLow,minMid,N,base:W[0],last:W[N-1],q});
```
