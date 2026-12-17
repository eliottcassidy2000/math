# Fifth-grid erasure curve and a direct matching certificate

On the [normalized five-grid nine-mover family](https://github.com/eliottcassidy2000/math/blob/a081152a4cd39bccf72b1c2adfebc856b95f69a5/research/lonely-runner-nine-mover-five-dyadic-grid-clearance.md), condition on failure of the four earlier grids at 1/16. With up to e erased sign pairs on the full /512 grid, the sharp guaranteed separation, in units of 1/512, is

| e | 0 | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
| Separation | 41 | 38 | 36 | 35 | 33 |

For two through four erasures this gives the sharp margin on the full bank; it does not price a smallest fixed sub-bank at those margins. The proof counts the minimum support sizes at thresholds 32 through 41 across the 196,608 marked lifts. These minima are 5,5,4,4,3,2,2,1,1,1. They give both directions of the erasure law: a support of size greater than e cannot vanish, and every support of size at most e can be erased entirely.

## At 38, all optimal banks come from a bipartite graph

[The one-erasure result](https://github.com/eliottcassidy2000/math/blob/09636b2510eb830f9457396482ded480fdb7f922/research/lonely-runner-fifth-grid-one-erasure-sharp-margin-fifty.md) gives the optimal size 50. Here is a direct lower certificate, in the style of [the disjoint ordinary-margin certificates](https://github.com/eliottcassidy2000/math/blob/f87a4fc466c29caf0e2e92e00957aeeca18e68f0/research/hardy-lonely-runner-fifth-grid-disjoint-margin-certificates.md), and a classification of every optimal bank.

The two-point physical supports force 24 named times into the bank. After including these, require each actual support to meet the added bank by its remaining deficit, zero, one, or two. A residual subset of another support with at least as large a deficit implies that larger constraint. The reduced two-point, one-hit constraints form a bipartite graph with 66 edges. The replay checks **26 disjoint explicit edges**, which certify a lower bound of 24+26 without searching any candidate banks. The graph has eleven components; their minimum vertex-cover sizes are 8,3,1,3,1,1,1,1,3,3,1. Every 26-element completion must restrict to a minimum cover of each. Their product gives 64 candidate covers; rechecking the full deficits leaves **four**. All share a 48-time core and select one of {27,229} and one of {101,155}, with the numerator convention /512. This is a fixed normalized family and does not assert that the same named numerators work before dilation.

```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}
function margin(n){
 const S=seed(), A=Array.from({length:128},(_,i)=>2*i+1), bit=i=>1n<<BigInt(i);
 const M=Array.from({length:512},(_,v)=>A.reduce((a,t,i)=>canonical(v*t,512)>=n?a|bit(i):a,0n));
 const pool=new Set;
 for(const V of S){function f(i,x){if(i===15){pool.add(x);return;}f(i+1,x&M[V[i]]);f(i+1,x&M[V[i]+256]);}f(0,(1n<<128n)-1n);}
 const freq=Array(129).fill(0),pop=v=>{let c=0;for(;v;v&=v-1n)c++;return c;};
 for(const s of pool)freq[pop(s)]++;
 const words=s=>[0,32,64,96].map(k=>Number(s>>BigInt(k)&0xffffffffn)).join(",");
 return {pool:[...pool],min:freq.findIndex(x=>x),freq};
}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const pts=x=>Array.from({length:128},(_,i)=>i).filter(i=>x>>BigInt(i)&1n).map(i=>2*i+1);
function compress(value){
 const {f,rs}=value,F=BigInt(f);
 const R=rs.map(s=>{const [v,d]=s.split(":");return [BigInt(v),+d];}).sort((a,b)=>pop(a[0])-pop(b[0])||b[1]-a[1]);
 const A=[];for(const [v,d] of R)if(!A.some(([w,c])=>c>=d&&(v&w)===w))A.push([v,d]);return {F,A};
}
function pairCensus(A){
 const E=A.filter(([v,d])=>pop(v)===2&&d===1);
 let todo=E.reduce((m,[v])=>m|v,0n),cs=[];
 while(todo){let x=todo&-todo;for(let c=true;c;){let y=x;for(const [v] of E)if(v&x)x|=v;c=y!==x;}todo&=~x;cs.push(x);}
 const choices=cs.map(x=>{
  const local=E.filter(([v])=>v&x).map(([v])=>v);
  let best=pop(x),arr=[],memo=new Set();
  function f(U,k){
   if(k>best||memo.has(U))return;memo.add(U);
   const v=local.find(v=>!(v&U));
   if(!v){if(k<best){arr=[];best=k;}arr.push(U);return;}
   for(let t=v;t;t&=t-1n)f(U|(t&-t),k+1);
  }
  f(0n,0);return {best,arr};
 });
 let count=0,example,winners=[];
 function f(i,U){if(i===choices.length){if(A.every(([v,d])=>pop(v&U)>=d)){count++;winners.push(U);if(!example)example=U;}return;}for(const a of choices[i].arr)f(i+1,U|a);}
 f(0,0n);
 return {count,example,winners,details:choices.map(({best,arr})=>[best,arr.length])};
}
const want=[5,5,4,4,3,2,2,1,1,1];let Q;
for(let d=32;d<=41;d++){
 let z=margin(d);if(z.min!==want[d-32])throw Error("margin");
 if(d===38)Q=z;
}
let F=0n;for(const v of Q.pool)if(pop(v)===2)F|=v;
const rs=[...new Set(Q.pool.filter(v=>pop(v&F)<2).map(v=>(v&~F).toString()+":"+(2-pop(v&F))))];
const {A}=compress({f:F.toString(),rs});
const E=A.filter(([v,d])=>pop(v)===2&&d===1), shift=t=>1n<<BigInt((t-1)/2);
const matching=[[199,83],[79,139],[183,195],[255,63],[239,227],[17,29],[157,145],[65,127],[1,193],[99,111],[191,129],[209,119],[243,47],[249,11],[55,67],[71,45],[245,207],[211,7],[189,201],[173,57],[117,135],[61,73],[155,101],[229,27],[247,81],[175,141]];
let occupied=F;for(const [a,b] of matching){
 const v=shift(a)|shift(b);if((occupied&v)||!E.some(([w])=>w===v))throw Error("matching");
 occupied|=v;
}
const rr=pairCensus(A),core=rr.winners.reduce((a,b)=>a&b)|F;
const variants=rr.winners.map(v=>pts(v&~core).join(",")).sort().join(";");
if(pop(F)!==24||matching.length!==26||E.length!==66||rr.count!==4||pop(core)!==48||
   variants!==["27,101","27,155","101,229","155,229"].sort().join(";"))throw Error("optimal banks");
for(const u of rr.winners)for(const v of Q.pool)if(pop((F|u)&v)<2)throw Error("physical replay");
console.log(pts(core),variants);

```
