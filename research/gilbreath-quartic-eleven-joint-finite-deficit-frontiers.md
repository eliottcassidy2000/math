# Exact joint finite-run deficits on the eleven-wheel

[Euler's sharp marginal deficits](https://github.com/eliottcassidy2000/math/blob/2b38afd38bb818f6d4c2098b8d7d05fcccc0e0ea/research/gilbreath-quartic-eleven-sharp-finite-run-deficit.md) need not be attained by the same walk. Here are all joint frontiers for arbitrary finite intervals and arbitrary safe starting palettes/phases. Keep the four-checkpoint guard (p−1,p,p+1,p+2) and the physical one-bit transitions with waivers. For the optimal lap pair (t,w), the two deficits are x=tL−11T, y=wL−11W. A pair listed below is realized by a walk, and every realized pair is coordinatewise dominated by a listed pair at that intercept.

| Lap pair | Joint Pareto frontier of (x,y) | Number of intercepts | First b |
|---|---|---:|---:|
| (2,1) | (15,13), (18,9) | 168 | 86 |
| (2,1) | (13,12), (18,9), (19,4) | 168 | 176 |
| (2,1) | (11,11), (18,9), (19,4) | 168 | 761 |
| (4,2) | (22,22), (36,18), (50,14) | 28 | 1031 |
| (2,1) | (13,12), (18,9) | 168 | 1151 |
| (4,3) | (36,27) | 28 | 2006 |

At **b=1031** the separately sharp numbers (50,22) cannot occur together. The exact three frontier points lie on **2x+7y=198**, which gives the sharp inequality
```
2T + 7W ≥ 2L − 18.
```
The three equality cost records (L,T,W) are (11,2,0), (9,0,0), (18,2,2). At **b=2006** the two marginal maxima (36,27) *are* attained simultaneously by a nine-step hold. Thus simultaneous optima for a full closed lap do not guarantee simultaneous finite-window savings, and the two intercept classes behave differently.

## A finite dominance proof rather than a horizon search

The [no-amortization theorem](https://github.com/eliottcassidy2000/math/commit/e36f80bb41b96db25c279f41fd4fa97176df26b2) says every directed cycle in the phase graph has both centered deficits nonpositive. Any route with a repeated (phase,palette) vertex can have that cycle removed, leaving the same endpoints and weakly improving **both** deficits. So the true frontiers come from simple paths even though the interval length is unrestricted. This is why extending to the two coordinates together is safe here: if either coordinate of a cycle could be positive, discarding repeated vertices would not be valid.

Initialize label (0,0) at all safe vertices. Propagate the additive weights (t−11a,w−11b) for a transition with toggle indicator a and waiver indicator b. Prune a label only if it is dominated **at the same named vertex**. All its future continuations are then dominated by those from the retained label. Each maintained label is witnessed; every path's label is either kept or dominated, and the process terminates because every undominated label at a vertex has a representative of simple-path length. Taking the union of the terminal frontiers and pruning once gives the table. Equality records above are carried with timestamps (start and end phase) and palette identity in the replay. There are 60 distinct full phase profiles among pointwise-safe intercepts; profiles are cached by their named masks, not by the pair of separate marginal deficits.

Archive draws: [the consecutive x-adic orders that obstruct a Kummer seam](https://github.com/eliottcassidy2000/math/commit/5b9d31ee86c4d56fe8e6e1c1d7589cb40c955d6d), [knight torus Hall blocking](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31), and [orthogonality costs on the icosahedral charts](https://github.com/eliottcassidy2000/math/commit/c33eca0a1d6130dfb4a98f3053d1195834df87a1) serve as separate examples where retaining compatibility matters more than combining marginal counts. This is a finite wheel comparison, not a prime-run bound.

```js
const census=()=>{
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

const hist={},ex={},cases={};const cache=new Map();
function add(A,x,y,m){
 if(A.some(q=>q[0]>=x&&q[1]>=y))return false;
 for(let j=A.length-1;j>=0;j--)if(A[j][0]<=x&&A[j][1]<=y)A.splice(j,1);
 A.push([x,y,m]);return true;
}
for(const [b,M] of B){
 const mk=M.join();let ans=cache.get(mk);
 if(!ans){
 const G=Array.from({length:d},(_,p)=>[p-1,p,p+1,p+2].reduce((s,v)=>s|1<<((v+d)%d),0));
 const S=Array.from({length:d},(_,p)=>E.map((_,i)=>i).filter(v=>!(M[v]>>p&1)));
 const N=Array.from({length:d},(_,p)=>adj.map((L,v)=>L.filter(z=>!(M[z]>>p&1)).map(z=>[z,v===z?0:1,v===z||!((M[v]|M[z])&G[p])?0:1])));
 const m=[],r=S.reduce((a,B,i)=>B.length<S[a].length?i:a,0);
 for(let f=1;f<=2;f++){
 let best=999;for(const u of S[r]){
  let x=new Int16Array(81);x.fill(999);x[u]=0;
  for(let k=1;k<=d;k++){let y=new Int16Array(81);y.fill(999);for(const v of S[(r+k-1)%d])if(x[v]<999)for(const a of N[(r+k)%d][v])y[a[0]]=Math.min(y[a[0]],x[v]+a[f]);x=y;}
  best=Math.min(best,x[u]);
 }m.push(best);}
 if(m[0]===999){cache.set(mk,{bad:true});continue;}
 const F=Array.from({length:891},()=>[]),Q=[];
 for(let p=0;p<d;p++)for(const u of S[p]){const i=81*p+u;add(F[i],0,0,[0,0,0,i]);Q.push([i,0,0,[0,0,0,i]]);}
 for(let k=0;k<Q.length;k++){
  const [i,x,y,Z]=Q[k], p=(Math.floor(i/81)+1)%d, u=i%81;
  if(!F[i].some(z=>z[0]===x&&z[1]===y))continue;
  for(const [v,a,w] of N[p][u]){
   const j=81*p+v,t=x+m[0]-11*a,g=y+m[1]-11*w, H=[Z[0]+1,Z[1]+a,Z[2]+w,Z[3]];
   if(add(F[j],t,g,H))Q.push([j,t,g,H]);
  }
  if(k>1e6)throw Error("unchecked positive cycle");
 }
 const K=[];for(let i=0;i<F.length;i++)for(const [x,y,z] of F[i])add(K,x,y,[...z,i]);
 K.sort((a,b)=>a[0]-b[0]);const P=K.map(z=>z.slice(0,2));ans={key:JSON.stringify([m,P]),info:[m,K]};cache.set(mk,ans);
 }if(ans.bad)continue;
 const k=ans.key;hist[k]=(hist[k]??0)+1;if(ex[k]===undefined){ex[k]=b;cases[b]=ans.info;}
}
return {hist,ex,cases,cache:cache.size};};return replay();};
const out=census();
if(JSON.stringify(out)!=="{\"hist\":{\"[[2,1],[[15,13],[18,9]]]\":168,\"[[2,1],[[13,12],[18,9],[19,4]]]\":168,\"[[2,1],[[11,11],[18,9],[19,4]]]\":168,\"[[4,2],[[22,22],[36,18],[50,14]]]\":28,\"[[2,1],[[13,12],[18,9]]]\":168,\"[[4,3],[[36,27]]]\":28},\"ex\":{\"[[2,1],[[15,13],[18,9]]]\":86,\"[[2,1],[[13,12],[18,9],[19,4]]]\":176,\"[[2,1],[[11,11],[18,9],[19,4]]]\":761,\"[[4,2],[[22,22],[36,18],[50,14]]]\":1031,\"[[2,1],[[13,12],[18,9]]]\":1151,\"[[4,3],[[36,27]]]\":2006},\"cases\":{\"86\":[[2,1],[[15,13,[13,1,0,251,405]],[18,9,[9,0,0,567,405]]]],\"176\":[[2,1],[[13,12,[12,1,0,729,864]],[18,9,[9,0,0,729,567]],[19,4,[15,1,1,297,567]]]],\"761\":[[2,1],[[11,11,[11,1,0,54,0]],[18,9,[9,0,0,54,783]],[19,4,[15,1,1,405,783]]]],\"1031\":[[4,2],[[22,22,[11,2,0,783,737]],[36,18,[9,0,0,783,621]],[50,14,[18,2,2,8,621]]]],\"1151\":[[2,1],[[13,12,[12,1,0,810,54]],[18,9,[9,0,0,810,648]]]],\"2006\":[[4,3],[[36,27,[9,0,0,864,702]]]]},\"cache\":60}")throw Error("joint deficit census");
```
