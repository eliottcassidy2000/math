# Sharp Pell-square ternary cutoffs at depths 14–33

Extend the [depth-13 cutoff table](https://github.com/eliottcassidy2000/math/blob/cf611ff103ca49349d0c465aa75bb0117611e02a/research/collatz-pell-ternary-mark-robust-cutoff-table-to-depth13.md) for exact recovery of e mod 3^a in the lane e≡1 mod 3, with one whole square report at every prime up to the cutoff. The three columns are the least maximal prime allowing one, two or three wrong reports. The last column counts full-depth lane reflections through the three-error cutoff.

| a | One wrong | Two wrong | Three wrong | Lane reflections |
|--:|--:|--:|--:|--:|
| 14 | 573956281 | 1492286329 | 1693171027 | 3 |
| 15 | 1492286329 | 2582803259 | 2955874841 | 2 |
| 16 | 3788111449 | 6973568801 | 10675586809 | 2 |
| 17 | 10847773691 | 15496819561 | 17563062169 | 3 |
| 18 | 15496819561 | 23245229339 | 34867844009 | 4 |
| 19 | 60437596283 | 134822330171 | 190610880587 | 2 |
| 20 | 181312788851 | 285916320881 | 313810596091 | 2 |
| 21 | 585779779369 | 836828256241 | 1422608035609 | 2 |
| 22 | 3828489272299 | 4518872583697 | 5774114968057 | 2 |
| 23 | 7908027021467 | 12615185962817 | 24477226495019 | 3 |
| 24 | 32196967158833 | 36715839742529 | 59310202661011 | 2 |
| 25 | 106758364789819 | 140649909167539 | 208432997922979 | 1 |
| 26 | 305023899399481 | 432117190815929 | 655801383708883 | 0 |
| 27 | 655801383708883 | 1250597987537867 | 2058911320946489 | 1 |
| 28 | 2745215094595321 | 5673444528830329 | 6634269811938689 | 1 |
| 29 | 8235645283785961 | 14000596982436131 | 28962019247980627 | 1 |
| 30 | 39531097362172609 | 59296646043258913 | 66296944534476979 | 0 |
| 31 | 48178524910147867 | 107475170953406779 | 170477857374369371 | 0 |
| 32 | 77826847931777323 | 151947655485850963 | 222362422662220921 | 0 |
| 33 | 1000630901979994139 | 1467591989570658073 | 1778899381297767361 | 1 |

**None of those reflections share a center modulo 3^a at the same depth.** This answers the deeper tested-center question negatively in this range only. This measures a verifier address, not the 84-step inverse exclusion.

## Why these thresholds are sharp

A strong row has square period m divisible by N=3^a. Every strong prime is ±1 mod 2N since m divides (p−(6/p))/2. Two targets differing modulo N cannot coincide directly in a strong row. They can coincide by reflection only if the lane center c≡2 mod 3 and their sum is c mod m. The replay below verifies distinct c mod N between all such rows at each depth, so at most one can hide a given pair. If there are n strong rows and any reflector, report distance is at least n−1; if none it is at least n.

For equality, choose Δ divisible by every weak period under the cutoff and by 2·3^(a−1); the lcm still has exact 3-adic valuation a−1. This makes e,e+Δ agree at every weak row. If a reflector is present, choose e by 2e+Δ≡c mod its full period. Every reflector encountered has either odd period or even center, also checked below, so this congruence is soluble and automatically in the lane. Thus the distance is exactly the number tracked in the replay. Worst-case correction of t wrong reports requires distance at least 2t+1. The same proof shows the full-depth rows alone suffice at each cutoff, and every earlier full prime prefix fails.

## Fast center check without a full discrete logarithm

For V=(5+2√6)² and W=(73−28√6)/25, compute m by factoring (p−(6/p))/2 and removing factors by exact powering. Testing W/V² in the subgroup of order m/3 determines whether the reflection enters the marked lane. The subgroup being tested is cyclic in the norm-one split or nonsplit algebra. Project into the 3-primary subgroup by raising to m/3^v, where v=v₃(m); recover c trit by trit with successive powers into the order-three subgroup. Only c mod N is needed to detect a clash, so the prime search never enumerates a period. Primality uses [Sinclair's exhaustive 64-bit Miller–Rabin bases](https://miller-rabin.appspot.com/), with a range guard. The following replay retains every strong prime, center and distance at each tested threshold.

```js
const mod=(x,n)=>(x%n+n)%n;
const mul=(x,y,n)=>[(x[0]*y[0]+6n*x[1]*y[1])%n,(x[0]*y[1]+x[1]*y[0])%n];
const id=x=>x[0]===1n&&x[1]===0n;
function pow(x,e,n){let y=[1n,0n];for(;e;e>>=1n,x=mul(x,x,n))if(e&1n)y=mul(y,x,n);return y}
function ip(p){if(p<2n)return false;for(const q of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(p===q)return true;if(p%q===0n)return false;}
 let t=p-1n,j=0;while(t%2n===0n){t/=2n;j++}
 for(const a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){if(a%p===0n)continue;let x=pow([a%p,0n],t,p)[0];if(x===1n||x===p-1n)continue;let yes=false;for(let z=1;z<j;z++){x=x*x%p;if(x===p-1n){yes=true;break;}}if(!yes)return false;}return true;}
function fac(m){const g=[];for(let d=2n;d*d<=m;d+=d===2n?1n:2n)if(m%d===0n){g.push(d);while(m%d===0n)m/=d;}if(m>1n)g.push(m);return g}
function info(p,N){const v=[49n,20n],chi=pow([6n,0n],(p-1n)/2n,p)[0]===1n?1n:-1n;let m=(p-chi)/2n;if(m%N||id(pow(v,m/3n,p))&&m%(3n*N)!==0n)return null;
 for(const d of fac(m))while(m%d===0n&&id(pow(v,m/d,p)))m/=d;
 if(m%N)return null;
 const inv=pow([25n,0n],p-2n,p)[0],W=[73n*inv%p,mod(-28n*inv,p)],vi2=pow([v[0],mod(-v[1],p)],2n,p);
 let refl=id(pow(mul(W,vi2,p),m/3n,p)), even=null;
 if(refl)even=m%2n!==0n||id(pow(W,m/2n,p));
 return [p,m,refl,even];}
function read3(p,m){
 let P=1n;while(m%(3n*P)===0n)P*=3n;
 const inv=pow([25n,0n],p-2n,p)[0],W=[73n*inv%p,mod(-28n*inv,p)],V=[49n,20n];
 const v=pow(V,m/P,p),w=pow(W,m/P,p),iv=[v[0],mod(-v[1],p)];
 const u=pow(v,P/3n,p),u2=mul(u,u,p);
 let r=w,c=0n;
 for(let k=1n;k<P;k*=3n){
   const z=pow(r,P/(3n*k),p);
   const j=id(z)?0n:z[0]===u[0]&&z[1]===u[1]?1n:z[0]===u2[0]&&z[1]===u2[1]?2n:-1n;
   if(j<0n)throw Error("trit");
   c+=j*k;r=mul(r,pow(iv,j*k,p),p);
 }if(!id(r))throw Error("residual");
 return c;
}
for(let a=14;a<=33;a++){
 const N=3n**BigInt(a),R=[],centers=new Set();let refl=false,finished=false;
 outer:for(let k=1n;k<=2000n;k++)for(const eps of [-1n,1n]){
   const p=2n*N*k+eps;if(p>=(1n<<64n))break outer;if(!ip(p))continue;
   const z=info(p,N);if(!z)continue;const m=z[1],c=z[2]?read3(p,m)%N:null;
   if(c!==null){if(!z[3]||c%3n!==2n||centers.has(String(c)))throw Error("unhandled "+[a,p,m,c]);centers.add(String(c));refl=true;}
   R.push({p:String(p),m:String(m),c:c===null?null:String(c),d:R.length+1-(refl?1:0)});
   if(R.at(-1).d>=7){finished=true;break outer;}
 }
 if(!finished)throw Error("did not finish "+a);
 console.log(JSON.stringify({a,rows:R,cut:[3,5,7].map(d=>R.find(x=>x.d>=d).p)}));
}
```
