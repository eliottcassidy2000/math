# Request capacity of the physical quartic period-65 wheel

The [corrected universal-period result](https://github.com/eliottcassidy2000/each-problem/blob/432e3ffc57d43b4f5a2c2e134155f889832bdc04/gilbreath/quartic-alias-physical-one-bit-period-65.md) uses actual changes of at most one request bit, not direct exchanges of opposite requests. At this period the number of simultaneous requests cannot be capped at three uniformly: **four really are necessary**. The failure under cap three is not an empty phase or a bad single seam at the exhibited intercept; it is a six-phase path obstruction.

The exact classification at period 65 depends only on b mod 15 for all the following constraints. Each listed residue represents 1001 full intercepts modulo 15015.

| Constraint | Successful b mod 15 | Full intercepts |
| --- | --- | ---: |
| At most 1 request | 1, 2, 4, 5, 7, 11, 13, 14 | 8008 |
| At most 2 requests | 1, 2, 4, 5, 6, 7, 8, 10, 11, 13, 14 | 11011 |
| At most 3 requests | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14 | 14014 |
| At most 4 requests | All | 15015 |
| At most 4, both palettes safe across the two handoff checkpoints | 1, 5, 6, 7, 11, 13, 14 | 7007 |

At b=0 with at most three requests, the number of attainable palettes from phase 1 through phase 6 is **19,20,12,12,4,0**. Every phase individually has some safe palette. The obstruction applies to any repeat length whose gcd with 15015 is 65, not just a single closed lap, since it rules out a contiguous path. With four requests, the universal period-65 result is verified again. This is all in the fixed wheel; it does not claim an actual prime run.

## Computation

Build the simultaneous-stop mask for each shift from the original offsets and named alias owners; the eight new offsets are paired exactly as in the [physical seam note](https://github.com/eliottcassidy2000/math/blob/2524baa3e771556fb320dce823096fa0c82aa0a8/research/gilbreath-quartic-period-39-one-bit-versus-ternary-move.md). For a given b, if j is a root of a stop shift, discard its forbidden palettes at phase j mod 65. The set of all these roots is exact by enumeration modulo 15015. Periodic schedule and modular wheel meet in every phase of this gcd by CRT, so there are no additional unchecked roots.

For legal palettes E,F the move condition is popcount(E XOR F)≤1, including staying. Propagate the set of reachable states through each safe phase, enforcing the request cap throughout. For the two-checkpoint guard, the old and new states must both survive at the phase before the transition and at the new phase. Test closure by starting with individual states at the most restrictive layer, propagating a full lap, and checking the final edge. The census scans full intercepts rather than assuming that reducing them modulo 15 preserves feasibility.

```js
const run=()=>{
const P=[3,5,7,11,13],W=15015,D=[0,2,6,8,30,32,36,38],N=D.map((a,i)=>a+(i<4?60:-60));
const mod=(x,p)=>(x%p+p)%p, f=j=> ((j*j)%W)**2+3*j;
const vals=Array.from({length:W},(_,j)=> (f(j)%W));
const ok=new Int32Array(W).fill(-1);
let good=0;
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let a=0,b=0; for(let i=0;i<8;i++) { if(P.slice(0,4).some(p=>(s+D[i])%p===0))a|=1<<i;if(P.some(p=>(s+N[i])%p===0))b|=1<<i; } ok[s]=a|(b<<8);good++;
}
const masks=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));


const R=Array.from({length:W},()=>[]);for(let j=0;j<W;j++)R[vals[j]].push(j);
const S=Array.from({length:W},(_,s)=>s).filter(s=>ok[s]>=0);

const B=masks.map(e=>(255^e)|(e<<8)), U=(1n<<81n)-1n;
const bank=S.map(s=>[s,B.reduce((M,x,i)=>(ok[s]&x)===x?M|1n<<BigInt(i):M,0n)]).filter(x=>x[1]);
const inv=new Map(masks.map((m,i)=>[m,i]));
const adj=masks.map(e=>{let a=1n<<BigInt(inv.get(e));for(let i=0;i<8;i++){const f=inv.get(e^(1<<i));if(f!==undefined)a|=1n<<BigInt(f);}return a;});
function stops(b,d){const z=Array(d).fill(0n);for(const [s,m] of bank)for(const j of R[mod(s-b,W)])z[j%d]|=m;return z;}
function reach(x){let s=0n;while(x){const b=x&-x;x^=b;s|=adj[b.toString(2).length-1];}return s;}
function seam(d,b){
 const S=stops(b,d);
 for(let j=0;j<d;j++){const a=U^S[j],z=U^S[(j+1)%d];if(!a||!z||(!(a&z)&&!(reach(a)&z)))return [j,a.toString(16),z.toString(16)];}
 return null;
}

const memo=new Map();
const expand=x=>{let y=memo.get(x);if(y===undefined){y=reach(x);memo.set(x,y);}return y;};
const layers=Array.from({length:5},(_,m)=>masks.reduce((x,e,i)=>e.toString(2).replace(/0/g,"").length<=m?x|1n<<BigInt(i):x,0n));
function solve(A,cap,guard){
 const V=layers[cap], S=A.map(x=>x&V),d=S.length;
 if(S.some(x=>!x))return false;
 let z=0,min=82;
 for(let i=0;i<d;i++){const k=S[i].toString(2).replace(/0/g,"").length;if(k<min){z=i;min=k;}}
 const step=(r,j)=>{const a=S[(j-1+d)%d],b=S[j];return guard?(expand(r&b)&a&b):(expand(r)&b);};
 for(let options=S[z];options;){const v=options&-options;options^=v;let r=v;
  for(let i=1;i<d&&r;i++)r=step(r,(z+i)%d);
  if(r&&(step(r,z)&v))return true;
 }
 return false;
}
const output={}, bands={};
for(let b=0;b<W;b++){
 const A=stops(b,65).map(x=>U^x);
 for(const [cap,guard] of [[1,0],[2,0],[3,0],[4,0],[4,1]]){
  const k=cap+":"+guard, o=output[k]??(output[k]={n:0,firstFail:null}); const z=(bands[k]??=Array(15).fill(0));
  if(solve(A,cap,guard)){o.n++;z[b%15]++;}else if(o.firstFail===null)o.firstFail=b;
 }
}
const W0=stops(0,65).map(m=>U^m);const F0=W0.flatMap((x,i)=> !(x&layers[3])?[[i,masks.filter((e,j)=>x>>BigInt(j)&1n)]]:[]);

const paths=[];
for(let s=0;s<65;s++){
 let x=W0[s]&layers[3], counts=[x.toString(2).replace(/0/g,"").length];
 for(let j=1;j<=5;j++){
  x=reach(x)&W0[(s+j)%65]&layers[3];counts.push(x.toString(2).replace(/0/g,"").length);
 }
 if(!x)paths.push([s,counts]);
}
return {output,bands,F0,paths};


};
const result=run();
if(JSON.stringify(result.bands)!=="{\"1:0\":[0,1001,1001,0,1001,1001,0,1001,0,0,0,1001,0,1001,1001],\"2:0\":[0,1001,1001,0,1001,1001,1001,1001,1001,0,1001,1001,0,1001,1001],\"3:0\":[0,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001],\"4:0\":[1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001,1001],\"4:1\":[0,1001,0,0,0,1001,1001,1001,0,0,0,1001,0,1001,1001]}" ||
 result.F0.length!==0 || result.paths[0].join()!=="1,19,20,12,12,4,0")
 throw Error("capacity census");
```
