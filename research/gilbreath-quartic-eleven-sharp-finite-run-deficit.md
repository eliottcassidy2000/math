# Sharp finite-interval deficit bounds for the eleven-wheel

The [no-amortization result](https://github.com/eliottcassidy2000/math/commit/e36f80bb41b96db25c279f41fd4fa97176df26b2) bounds the average cost of long routes. A short interval can begin in a favorable phase. For any L consecutive transitions, starting at any phase and palette, write T and W for toggles and waivers on that interval. On an intercept with optimal one-lap pair (t,w), the exact universal additive deficits are

`11T ≥ tL−D_T`, and `11W ≥ wL−D_W`.

| (t,w) | (D_T,D_W) | Intercepts | First intercept |
|---|---|---:|---:|
| 2, 1 | 18, 13 | 168 | 86 |
| 2, 1 | 19, 12 | 168 | 176 |
| 2, 1 | 19, 11 | 168 | 761 |
| 4, 2 | 50, 22 | 28 | 1031 |
| 2, 1 | 18, 12 | 168 | 1151 |
| 4, 3 | 36, 27 | 28 | 2006 |

Each deficit is sharp **separately**, not necessarily on the same interval. For example, among the (4,2) intercepts the toggle deficit can be as large as 50 in the scaled units, whereas the (4,3) intercepts have toggle deficit at most 36. The greater waiver requirement does not mean a greater ability to defer toggles.

## Phase potential

Use the full layered graph with vertices (phase,palette), keeping only safe palettes. A legal move carries centered edge weight 11c−m for the chosen cost c and its optimum m per lap. Add a zero-cost edge from an auxiliary source to every vertex (the start of the interval is free). Normed shortest-path distances D(v) are nonpositive, and finite: the existing average bound forbids a negative cycle, or finite converged relaxations certify that directly. Every interval with this cost has centered weight at least min_v D(v), since it can start at any vertex. Conversely some shortest walk achieves that minimum, and the auxiliary edge simply chooses its start. Thus the deficit is exactly −min_v D(v); the method works on individual transitions, without aligning the ends to a common phase or bounding only complete laps.

The replay minimizes each one-lap objective first, excludes infeasible intercepts, then computes the two full phase potentials by queue relaxation. This prices a finite modular route, not a prime interval.
```js
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const d=11,R=new Uint16Array(Q);
for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
const U=(1<<d)-1,B=[];
for(let b=0;b<Q;b++){const M=banks.map(B=>B.reduce((m,s)=>m|R[norm(s-b)],0)); if(!M.reduce((x,y)=>x&y,U))B.push([b,M]);}

const hist={},ex={};
for(const [b,M] of B){
 const G=Array.from({length:d},(_,p)=>[p-1,p,p+1,p+2].reduce((s,v)=>s|1<<((v+d)%d),0));
 const S=Array.from({length:d},(_,p)=>E.map((_,i)=>i).filter(v=>!(M[v]>>p&1)));
 const N=Array.from({length:d},(_,p)=>adj.map((L,v)=>L.filter(z=>!(M[z]>>p&1)).map(z=>[z,v===z?0:1,v===z||!((M[v]|M[z])&G[p])?0:1])));
 const m=[];
 for(let f=1;f<=2;f++){
  let best=999;for(const u of S[0]){
  let x=Array(81).fill(999);x[u]=0;
  for(let k=1;k<=d;k++){
   let y=Array(81).fill(999);
   for(const v of S[k-1])if(x[v]<999)for(const a of N[k%d][v])y[a[0]]=Math.min(y[a[0]],x[v]+a[f]);
   x=y;
  }best=Math.min(best,x[u]);
  }m.push(best);
 }
 if(m[0]===999)continue;
 const v=[];
 for(let f=1;f<=2;f++){
 const D=new Int32Array(891),L=S.flatMap((l,p)=>l.map(z=>81*p+z)),Q=L.slice(),inside=new Uint8Array(891);for(const i of L)inside[i]=1;
 let steps=0;
 for(let k=0;k<Q.length;k++){
  const i=Q[k],p=((i/81)|0)+1, j=i%81;inside[i]=0;
  for(const a of N[p%11][j]){
   const z=81*(p%11)+a[0],w=11*a[f]-m[f-1];
   if(D[z]>D[i]+w){D[z]=D[i]+w;if(!inside[z]){Q.push(z);inside[z]=1;}}
  }
  if(++steps>1e6)throw Error("negative cycle");
 }
 v.push(-Math.min(...D));
 }
 const k=JSON.stringify([m,v]);hist[k]=(hist[k]??0)+1;ex[k]??=b;
}
return {hist,ex};};const t=replay();if(JSON.stringify(t)!=="{\"hist\":{\"[[2,1],[18,13]]\":168,\"[[2,1],[19,12]]\":168,\"[[2,1],[19,11]]\":168,\"[[4,2],[50,22]]\":28,\"[[2,1],[18,12]]\":168,\"[[4,3],[36,27]]\":28},\"ex\":{\"[[2,1],[18,13]]\":86,\"[[2,1],[19,12]]\":176,\"[[2,1],[19,11]]\":761,\"[[4,2],[50,22]]\":1031,\"[[2,1],[18,12]]\":1151,\"[[4,3],[36,27]]\":2006}}")throw Error("deficit census");
```
