# Continuous Collatz exponent obstruction through 845/1024

The exact continuous marked envelope has survivor mass **Ω((1931817/2000000)^t)** for every λ>0 and **0<b≤845/1024**. This strengthens [the downward-grid obstruction at 3/4](https://github.com/eliottcassidy2000/math/blob/389b91d7755af918cf4eb58b7a58f3d86be9070d/research/shannon-collatz-continuous-exponent-lower-intercept-three-quarters.md). The new survival rate lower bound 0.9659085 exceeds the minimum multiplier rate ρ; use the unnormalized moment at q=49/100, bounded above by (71202510+121978902)/10^8<1.931817. The rational hundredth-power comparisons are in the replay.

Use the exact coordinate X=bA+B. It updates by X/2 and (3X+1)/2. Place the grid at heights r·2^k/2048 for 2048≤r<4096 and −1≤k≤35; keep only those above 33/40 and at most 2^35. These are 72,397 states, and the least is exactly 845/1024. Round each map downward or kill it below the grid. Account for two all-odd initial letters: the coefficient cannot yet have certified and the exact coordinate is (9b+5)/4>1, so use the grid register 1. The true coordinate starts *strictly above* the lower register and stays strictly above because both affine maps strictly increase, even across rounding and at the cap. This includes equality at the least grid height, whereas a non-strict comparison would only prove b<845/1024.

Let A be the integer two-successor operator of this lower register (zero for a killed child). The replay uses power iteration solely to propose positive integer entries w. Exact products verify that 10^6 A w ≥ 1931817 w in every row. The smallest slack is 11,240,193,320 and w(1)=492,561,741; max w=10^13. Hence the true survivor mass is at least (1/4)·[w(1)/max w]·(1931817/2000000)^{t−2} for t≥2.

With the [continuous upper certificate at 21/20](https://github.com/eliottcassidy2000/math/blob/a95c1d52c5c09698a646d68eb0a8dc1f0b4098ba/research/collatz-exact-envelope-intercept-twenty-one-twentieths.md) and [openness of the slow-rate region](https://github.com/eliottcassidy2000/math/blob/73068640da8c42afb744b78873225bd263fefe76/research/gauss-collatz-continuous-intercept-obstruction-thirty-three-sixty-fourths.md), this gives **845/1024 < b_crit ≤ 21/20**. This is a continuous survival obstruction, not a statement about a particular positive integer or about the integer-cylinder bound.

```js

const D=2048,K=35,scale=2*D,cap=2**K*scale,V=[];
for(let k=-1;k<=K;k++)for(let r=D;r<2*D;r++){let x=r*2**(k+1);if(40*x>33*scale&&x<=cap)V.push(x);}
const N=V.length,idx=x=>{let l=-1,r=N;while(l+1<r){let m=(l+r)>>1;if(V[m]<=x)l=m;else r=m}return l+1};
const E=Int32Array.from(V,x=>idx(Math.floor(x/2))),O=Int32Array.from(V,x=>idx(Math.floor((3*x+scale)/2)));
let a=new Float64Array(N+1).fill(1),z=new Float64Array(N+1);a[0]=0;
for(let j=1;j<=1250;j++){let M=0;for(let i=0;i<N;i++){const y=(a[E[i]]+a[O[i]])*.5;z[i+1]=y;if(y>M)M=y;}
for(let i=1;i<=N;i++)z[i]/=M;[a,z]=[z,a];}
const w=Float64Array.from(a,x=>Math.round(x*1e13));
let minSlack=null,minWeight=Infinity,maxWeight=0;
for(let i=0;i<N;i++){
const x=w[i+1],s=w[E[i]]+w[O[i]],u=1000000n*BigInt(s),v=1931817n*BigInt(x);
if(!Number.isSafeInteger(x)||x<=0||u<v)throw Error('certificate '+i);
minSlack=minSlack===null||u-v<minSlack?u-v:minSlack;minWeight=Math.min(minWeight,x);maxWeight=Math.max(maxWeight,x);}
if(N!==72397||w[idx(scale)]<=0)throw Error('size/start');
console.log({N,minSlack:minSlack.toString(),minWeight,maxWeight,start:w[idx(scale)],first:V[0]/scale});

const C=10n**800n;
if(!(71202510n**100n*2n**49n>C && 121978902n**100n*2n**49n>3n**49n*C
  && 71202510n+121978902n<193181700n))throw Error('rho comparison');

```
