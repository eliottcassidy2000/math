# Exact onset of the mod-eleven sharp-tent scale law

The [three-slope law](https://github.com/eliottcassidy2000/math/blob/e5273508593739eebf93b11d9ff6cfb1f72694d3/research/gilbreath-mod-eleven-tent-exact-three-scale-slopes.md) holds permanently from **307,114,861**. The last exception is 307,114,860, where word 1223341 beats the eventual word 2708826 by 150,660,120 span units. The result is for the unmarked wheel-admissible envelope, not consecutive-prime occurrence.

## Normalize before comparing spans

Let F be the exact set of wheel primes dividing s, with product G. Every admissible translation is divisible by G. Write s=Gt and m=Gu. Then the normalized half-span is tT+25u, and at p outside F the local condition is u/t in the unit mask. At p in F there is no remaining condition. For the respective slopes 352, 216, 200, the largest normalized first translations across all the allowed profiles are 714, 552, 10. To get them, only nontrivial masks matter, and identical sets of active primes need only be checked once per winning word.

The second smallest shape sum exceeds the winning one by 27 or 5 in the 352 regime, by 8 or 4 in the 216 regime, and by 4 in the 200 regime. Enumerate these gaps by keeping the two smallest sums instead of one, with the same monotone failed-mask pruning as the slope census (ties counted separately). Therefore a different word can only tie or win if t times its regime's shape-sum gap is at most 25(u0−1), where u0 is the winner's minimum normalized translation. The test yields 6,882 candidate scales over all regimes. Exactly six are at least 307,114,860, as shown below.

| Scale | Result of direct shape check |
|--:|:--|
| 478,056,150 | eventual word strictly wins |
| 398,380,125 | eventual word strictly wins |
| 371,821,450 | eventual word strictly wins |
| 366,509,715 | eventual word strictly wins |
| 340,433,925 | eventual word strictly wins |
| 307,114,860 | a challenger strictly wins |

At the last scale F has mask 243 in ascending prime order; the two active wheels are 7 and 11, G=1,448,655 and t=212. The eventual word has (T,u)=(108,41) and word 1223341 has (112,5). The latter's span is 69,155,892,390 versus 69,306,552,510. Because the prefilter excludes all other larger scales, the witness establishes the sharp cutoff without needing to classify the remaining 6,876 candidates.

## Replay

```js
const P=[3,5,7,11,13,17,19,23], W=[3722040,2708826,611675], B=[176,108,100];
const Z=new Int16Array(25), A=new Int16Array(256).fill(30000),
 B2=new Int16Array(256).fill(30000);
const range=n=>Array.from({length:n},(_,i)=>i);
const mode=f=>!(f&1)?0:(f&7)===7?2:1;
function fill(w){
 let x=0,lo=0,total=0; Z[0]=Z[1]=0;
 for(let j=0;j<22;j++){
  x+=(w>>j&1?1:-1)*(j<11?j+1:22-j);
  Z[j+2]=x; lo=Math.min(lo,x); total+=x;
 }
 Z[24]=x;
 for(let i=0;i<25;i++)Z[i]-=lo;
 return total+x-25*lo;
}
function mask(p,first=false){
 let out=0;
 for(let m=0;m<p;m++){
  let x=0,s=1;
  for(const v of Z){x=(x+2*(v+m))%p;s|=1<<x;if(s===(1<<p)-1)break;}
  if(s!==(1<<p)-1){out|=1<<m;if(first)return out;}
 }
 return out;
}
for(let w=0;w<1<<22;w++){
 const T=fill(w); let f=0;
 for(let i=0;i<P.length&&T<=B2[f];i++)if(!mask(P[i],true))f|=1<<i;
 if(T>B2[f])continue;
 for(let g=f;g<256;g=(g+1)|f){
  if(T<A[g]){B2[g]=A[g];A[g]=T;}else if(T<B2[g])B2[g]=T;
 }
}
const M=W.map(w=>{fill(w);return P.map(p=>mask(p));});
const L=range(256).map(f=>{
 const q=mode(f), I=range(8).filter(i=>!(f>>i&1));
 const J=I.filter(i=>M[q][i]!==((1<<P[i])-1));
 const G=P.reduce((a,p,i)=>f>>i&1?a*p:a,1), gap=B2[f]-A[f];
 if(A[f]!==B[q]||!gap)throw Error("bounds");
 return {f,q,I,J,G,gap};
});
function permits(p,k,t,u){
 return range(p).some(i=>(k>>i&1)&&i*t%p===u%p);
}
function min(q,J,t){
 for(let u=1;;u++)if(J.every(i=>permits(P[i],M[q][i],t,u)))return u;
}
const max=[0,0,0],seen=new Set();
for(const {q,J} of L){
 const key=q+":"+J;
 if(seen.has(key))continue;seen.add(key);
 const prod=J.reduce((a,i)=>a*P[i],1);
 for(let t=0;t<prod;t++)if(J.every(i=>t%P[i]))
  max[q]=Math.max(max[q],min(q,J,t));
}
if(String(max)!=="714,552,10")throw Error("translations");
let count=0;const C=[];
for(const {f,q,I,J,G,gap} of L)
 for(let t=1;t*gap<=25*(max[q]-1);t++){
  if(I.some(i=>t%P[i]===0))continue;
  const u=min(q,J,t);
  if(t*gap>25*(u-1))continue;
  count++;
  if(G*t>=307114860)C.push({f,G,t,I,V:B[q]*t+25*u,T0:B[q],bad:0});
 }
if(count!==6882||C.length!==6)throw Error("rays");
for(let w=0;w<1<<22;w++){
 const T=fill(w);
 for(const c of C){
  const cap=Math.floor((c.V-1-c.t*T)/25);
  if(T<=c.T0||cap<1)continue;
  const rules=c.I.map(i=>[P[i],mask(P[i])]);
  for(let u=1;u<=cap;u++)if(rules.every(([p,k])=>permits(p,k,c.t,u))){
   c.bad++; break;
  }
 }
}
if(C.some(c=>(c.bad>0)!==(c.G*c.t===307114860)))throw Error("cutoff");
const c=C.find(c=>c.bad>0), T=fill(1223341);
if(T!==112||!c.I.every(i=>permits(P[i],mask(P[i]),c.t,5))||
   c.V-c.t*T-25*5!==52)throw Error("last witness");
console.log({max,count,C});
```
