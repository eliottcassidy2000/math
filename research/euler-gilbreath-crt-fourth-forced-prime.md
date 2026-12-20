# Fourth forced prime: a 10^-90 bracket for the length-23 CRT crossover

The [compactification theorem](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md) gives attainment by an infinite bank. The next forced choice, after the [third slot](https://github.com/eliottcassidy2000/math/blob/0be0fb4c83bc20a21fb19d76d6e7d3aa5ffd639e/research/euler-gilbreath-crt-third-forced-prime.md), is **403,012,605,789,184,947,282,343**. It is the first eligible prime, certified by integer arithmetic and Pocklington. The new bracket has width **10^-90**.

Keep the certified prefix of mass S, with single-slot score U−Vx and two-slot mixed coefficient W. Let a=1/(p−27), r=(U−Va)/(V−Wa), B=S+a+r. Replay gives 8·10^-47<r<9·10^-47 and V−Wa>0.4. The previous upper endpoint S+U/V exceeds B by (−W)a r/V<10^-67 using |W|≤36, V>0.4, a<2.5·10^-24. Thus every bank of mass X≥B−10^-90 must retain the entire earlier forced prefix.

Write v=X−S−a; the old upper bound gives 0<v≤U/V−a<10^-44. The fixed-mass upper relaxation keeping a uses (a,v): concentration increases the score. If a is omitted, all remaining caps are at most b=1/(p+2−27) since all eligible primes are odd. The most concentrated profile in this relaxed box is (b,a+v−b), with second coordinate positive and smaller than b. Its product exceeds av by (a−b)(b−v). Here a−b=2ab>10^-47 and b−v>2·10^-24, so the strict pair-transfer estimate charges more than 2.5·10^-72. The reference upper score, (V−Wa)(B−X), is at most 16·10^-90. Thus the new prime is forced, and X>B is impossible.

For the lower bound keep a and disperse r−10^-90 over much larger primes. The linear margin exceeds 0.4·10^-90. The cost of replacing a lump by diffuse mass is at most 18r²<1.46·10^-91 by comparing the three products. Finite winning banks approach B−10^-90. Every optimal infinite bank contains p by the finite-truncation theorem. This certifies another slot, not the full greedy tail or any consecutive-prime attainment.

## Standalone exact replay (JavaScript)

For each large candidate n, the listed certified divisors of n−1 have product F>√n. The modular checks force every prime divisor of n to be 1 mod F. The intervening odd composite exclusions use base-2 strong witnesses, not a probabilistic primality bound.

```js
const N=10n**115n,dv=(a,b)=>a/b,up=(a,b)=>(a+b-1n)/b; const B=1698349, C=new Uint8Array(B+1); for(let i=2;i*i<=B;i++)if(!C[i])for(let k=i*i;k<=B;k+=i)C[k]=1;
let z=[1,2,4].map(()=>[N,N]);
function add(p){const d=BigInt(p)-27n;z=z.map(([l,h],i)=>[l*(d-[1n,2n,4n][i])/d,up(h*(d-[1n,2n,4n][i]),d)]);}
function uvw(){return [[-N+4n*z[0][0]-4n*z[1][1]+z[2][0],-N+4n*z[0][1]-4n*z[1][0]+z[2][1]],[4n*z[0][0]-8n*z[1][1]+4n*z[2][0],4n*z[0][1]-8n*z[1][0]+4n*z[2][1]],[4n*z[0][0]-16n*z[1][1]+16n*z[2][0],4n*z[0][1]-16n*z[1][0]+16n*z[2][1]]];}
function cutoff(){const [u,v]=uvw(); const a=27n+v[0]/u[1],b=27n+v[1]/u[0];if(a!==b)throw Error("interval");return a;}
function pow(a,d,n){let r=1n;for(;d;d>>=1n,a=a*a%n)if(d&1n)r=r*a%n;return r;}
function mr(n,a){let d=n-1n,k=0;while(!(d&1n)){k++;d>>=1n;} let q=pow(BigInt(a),d,n);if(q===1n)return true;for(let i=0;i<k;i++,q=q*q%n)if(q===n-1n)return true;return false;}
for(let p=389;p<=B;p++)if(!C[p])add(p);
add(11769343n);add(4998521519209n);

const p=403012605789184947282343n,m=403012605789184947282329n;
if(cutoff()!==m)throw Error("cutoff");
for(let n=m+1n;n<p;n++)if(n%2n && mr(n,2))throw Error("unexcluded odd");
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
for(const q of [313n,2356469n])for(let i=2n;i*i<=q;i++)if(q%i===0n)throw Error("leaf");
for(const [n,qs] of [[10160830403473n,[2356469n,313n]],[1077048022768139n,[10160830403473n]],[p,[1077048022768139n]]]){
 const F=qs.reduce((a,b)=>a*b,1n);
 if(F*F<=n||(n-1n)%F||pow(2n,n-1n,n)!==1n||
   qs.some(q=>gcd(pow(2n,(n-1n)/q,n)-1n,n)!==1n))throw Error("Pocklington");
}
const [u,v,w]=uvw(),d=p-27n;
if(u[0]<=0n||5n*v[0]<=2n*N||w[1]>=0n)throw Error("wrong signs");
const lo=(u[0]*d-v[1])*N/(v[1]*d-w[0]), hi=up((u[1]*d-v[0])*N,v[0]*d-w[1]);
if(10n**47n*lo<=8n*N||10n**47n*hi>=9n*N)throw Error("remainder");
```
