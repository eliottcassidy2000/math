# Fifth forced prime and a 10^-179 CRT crossover bracket

After the [fourth slot](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/research/euler-gilbreath-crt-fourth-forced-prime.md), every exact optimizer also contains **12,214,889,743,574,365,291,243,329,375,158,983,899,331,175,629**. A recursive Pocklington certificate proves primality. The 34 intervening odd integers above the truncated cutoff all fail the base-2 strong test. No probable-prime assertion is used.

For the previously fixed prefix use mass S and coefficients U,V,W as in the fourth-slot proof. Let a be the new weight, r=(U−Va)/(V−Wa), B=S+a+r. The replay proves 4.5·10^-91<r<4.6·10^-91, V>0.4 and W<0. The upper endpoint S+U/V from the fourth slot exceeds B by (−W)ar/V<10^-134, using a<9·10^-47 and |W|≤36. Thus near B all earlier marks are still forced. The old upper endpoint gives 0<v=X−S−a≤U/V−a<10^-89 for X≥B−10^-179.

The fixed-mass relaxation is (a,v), or (b,a+v−b) if the first prime is omitted, with b=1/(p+2−27). Here a−b=2ab>10^-92 and b−v>8·10^-47. The same strict pair-transfer bound therefore charges at least 10^-139 in score, more than the available slack 16·10^-179. With the first prime the fractional upper bound is B. For the lower bound disperse r−10^-179 over arbitrarily large primes, paying at most 18r²<3.81·10^-180 against a margin greater than 0.4·10^-179. This yields [B−10^-179,B]. The [eventual classification](https://github.com/eliottcassidy2000/math/blob/51b464606d7632b7b2f78df580207587e3f25c91/research/gilbreath-crt-optima-eventually-greedy-finite-many.md) still does not tell whether all optimizers follow greedy beginning at this slot.

## A local exit test, not a global entrance threshold

At any such certified prefix let p be the first eligible prime, y=27+V/U, g=p−y, and a=1/(p−27). If a is sufficiently small and g≤1/(512√a), one exact primality and prime-gap certificate is enough to force the slot, without a second greedy prime. Indeed r≤U/V−a=g a(U/V)≤2g a²≤a^(3/2)/256. Allowing omission with cap b as above costs (a−b)(b−v)/8≥a³/16 for sufficiently small a (b≥a/2, b−v≥a/2). The upper score slope is at most 16. The dispersion budget loss 50r² is below a³/256, smaller than the omission loss converted to mass. This is a test on individual greedy cutoffs, not a claim that the bound holds at all of them, and none of these results asserts consecutive-prime attainment.

## Exact replay

```js
const N=10n**240n,dv=(a,b)=>a/b,up=(a,b)=>(a+b-1n)/b; const B=1698349, C=new Uint8Array(B+1); for(let i=2;i*i<=B;i++)if(!C[i])for(let k=i*i;k<=B;k+=i)C[k]=1;
let z=[1,2,4].map(()=>[N,N]);
function add(p){const d=BigInt(p)-27n;z=z.map(([l,h],i)=>[l*(d-[1n,2n,4n][i])/d,up(h*(d-[1n,2n,4n][i]),d)]);}
function uvw(){return [[-N+4n*z[0][0]-4n*z[1][1]+z[2][0],-N+4n*z[0][1]-4n*z[1][0]+z[2][1]],[4n*z[0][0]-8n*z[1][1]+4n*z[2][0],4n*z[0][1]-8n*z[1][0]+4n*z[2][1]],[4n*z[0][0]-16n*z[1][1]+16n*z[2][0],4n*z[0][1]-16n*z[1][0]+16n*z[2][1]]];}
function cutoff(){const [u,v]=uvw(); const a=27n+v[0]/u[1],b=27n+v[1]/u[0];if(a!==b)throw Error("interval");return a;}
function pow(a,d,n){let r=1n;for(;d;d>>=1n,a=a*a%n)if(d&1n)r=r*a%n;return r;}
function mr(n,a){let d=n-1n,k=0;while(!(d&1n)){k++;d>>=1n;} let q=pow(BigInt(a),d,n);if(q===1n)return true;for(let i=0;i<k;i++,q=q*q%n)if(q===n-1n)return true;return false;}
for(let p=389;p<=B;p++)if(!C[p])add(p);
add(11769343n);add(4998521519209n);


add(403012605789184947282343n);
const m=12214889743574365291243329375158983899331175560n;
const p=12214889743574365291243329375158983899331175629n;
if(cutoff()!==m)throw Error("cutoff");
for(let n=(m+1n)|1n;n<p;n+=2n)if(mr(n,2))throw Error("composite witness");
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const chain={"23007797287915543":[["13841981","677333"],["2","2"]],"276093567454986517":[["23007797287915543"],["2"]],"1709019182546366540231":[["276093567454986517"],["2"]],"60882117108569":[["3676721","295693"],["2","2"]],"12214889743574365291243329375158983899331175629":[["1709019182546366540231","60882117108569"],["2","2"]]};
const seen=new Set();
function prime(n){
 if(seen.has(n))return;
 const row=chain[n];
 if(!row){if(n<2n||n>=100000000n)throw Error("missing proof");for(let i=2n;i*i<=n;i++)if(n%i===0n)throw Error("composite");}
 else{
  const qs=row[0].map(BigInt), F=qs.reduce((a,b)=>a*b,1n);
  if(F*F<=n||(n-1n)%F)throw Error("factor screen");
  for(const q of qs){
   prime(q);
   if(pow(2n,n-1n,n)!==1n||gcd(pow(2n,(n-1n)/q,n)-1n,n)!==1n)throw Error("Pocklington");
  }
 }
 seen.add(n);
}
prime(p);
const [u,v,w]=uvw(),d=p-27n;
if(u[0]<=0n||5n*v[0]<=2n*N||w[1]>=0n)throw Error("sign");
if(10n**92n*((u[0]*d-v[1])*N/(v[1]*d-w[0]))<=45n*N||
   10n**92n*up((u[1]*d-v[0])*N,v[0]*d-w[1])>=46n*N)throw Error("remainder");
```
