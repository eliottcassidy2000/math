# The eleven-wheel has no amortized saving from longer schedules

[Euler's joint one-lap census](https://github.com/eliottcassidy2000/math/blob/4aa87244ca58be83221f52816f27f6c845f504b6/research/gilbreath-quartic-eleven-guard-waiver-toggle-pareto.md) finds the three optimal pairs for the four-checkpoint guard. The new question is whether a spatially longer repeat, or an indefinitely changing schedule, can average fewer waivers per eleven checkpoints. **It cannot.**

| Intercepts | Optimal toggles per lap | Optimal waivers per lap | Longer schedules |
|---:|---:|---:|---|
| 672 | 2 | 1 | No cheaper average for either cost |
| 28 | 4 | 2 | No cheaper average for either cost |
| 28 | 4 | 3 | No cheaper average for either cost |
| 28 | impossible | impossible | No physical move across phase 5→6, even with every guard waived |
| 14,259 | impossible | impossible | A pointwise common stop |

The first three rows attain the two bounds together by repeating the already known one-lap optimal route. In the fourth row **both phase sets contain safe palettes**, but none of the 27 states at phase 5 can extend to any state at phase 6. These 28 intercepts are exactly b≡56,58,62,64 (mod 2145). The dependence only on b mod 2145 for these projections comes from f being a permutation modulo 7: changing the independent mod-7 intercept digit cannot affect stop feasibility at a fixed mod-11 phase.

## The comparison is a return potential, not a same-state search

Fix an intercept and choose any named starting phase. Compute the min-plus one-lap matrix C on the safe palettes there, including off-diagonal start/end pairs. Do this separately for toggle costs and waiver costs, using the same physical transitions. An edge u→v of the weighted lap graph is an actual eleven-step traversal, with cheapest weight C(u,v). For each cost, let m be its known one-lap optimum. Subtract m from every finite lap-edge weight, and start shortest-distance relaxation with all vertex distances zero. If relaxation stabilizes, its labels π satisfy
```
C(u,v) ≥ m + π(v) − π(u).
```
The replay verifies stabilization for all feasible intercepts and both cost matrices. Along any run of K complete laps the potentials telescope, giving total cost at least Km−(max π−min π). For a closed multi-lap run there is no boundary term. This proves both the exact periodic and infinite-run average statements. Conversely repeating the one-lap witness attains m. The 28 finite obstructions are checked at the raw phase boundary and do not depend on a diagonal argument. This does not close any actual prime-interval result.

Archive draws: [the Chebyshev–Pell conductor staircase](https://github.com/eliottcassidy2000/math/blob/b4691c20879dc01aa0b9be01e7c295eba06f7760/01-canon/theorems/THM-3819-chebyshev-pell-berggren-return-conductor-staircase.md) suggests separating boundary cocycles from whole returns; [the Catalan eleven-sheeted torus](https://github.com/eliottcassidy2000/math/commit/e961df85edba3014af9b47feb726b798126db194) keeps its degree distinct from a period; [the additive inverse min-plus envelope](https://github.com/eliottcassidy2000/math/commit/7d5364b2829cc3451b1ae37923641a59a1890f65) motivates retaining the cheapest intermediate route in each named state.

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

const result={},example={},periods={},death={};let stable=0;
function check(C,base){
 const n=C.length;let D=new Int16Array(n),changed=false;
 for(let i=0;i<n;i++){changed=false;
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(C[u][v]<1000&&D[v]>D[u]+C[u][v]-base){D[v]=D[u]+C[u][v]-base;changed=true;}
  if(!changed)return {negative:false,pot:[...D]};
 }return {negative:true};
}
function mean(C){
 const n=C.length;const f=[new Int16Array(n)];for(let k=1;k<=n;k++){const a=new Int16Array(n);a.fill(1000);for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[j]=Math.min(a[j],f[k-1][i]+C[i][j]);f.push(a);}
 let r=[1000,1];
 for(let i=0;i<n;i++)if(f[n][i]<1000){
 let l=[-1000,1];for(let k=0;k<n;k++)if(f[k][i]<1000){const t=[f[n][i]-f[k][i],n-k];if(t[0]*l[1]>l[0]*t[1])l=t;}
 if(l[0]*r[1]<r[0]*l[1])r=l;
 }
 const g=(a,b)=>b?g(b,a%b):a,k=g(Math.abs(r[0]),r[1]);return [r[0]/k,r[1]/k];
}
for(const [b,M] of B){
 const G=Array.from({length:d},(_,p)=>[p-1,p,p+1,p+2].reduce((s,v)=>s|1<<((v+d)%d),0));
 const N=Array.from({length:d},(_,p)=>adj.map((L,v)=>L.filter(z=>!(M[z]>>p&1)).map(z=>[z,v===z?0:1,v===z||!((M[v]|M[z])&G[p])?0:1])));
 const W=Array.from({length:d},(_,p)=>E.map((_,i)=>i).filter(i=>!(M[i]>>p&1)));
 let root=W.reduce((a,c,i)=>c.length<W[a].length?i:a,0),J=W[root], Ct=[],Cw=[],bt=1000,bw=1000;
 for(const u of J){
  let x=new Int16Array(81),y=new Int16Array(81);x.fill(1000);y.fill(1000);x[u]=0;y[u]=0;
  for(let k=1;k<=d;k++){
   const v=new Int16Array(81),w=new Int16Array(81);v.fill(1000);w.fill(1000);
   for(const t of W[(root+k-1)%d])for(const [j,a,c] of N[(root+k)%d][t]){v[j]=Math.min(v[j],x[t]+a);w[j]=Math.min(w[j],y[t]+c);}
   x=v;y=w;
  }
  bt=Math.min(bt,x[u]);bw=Math.min(bw,y[u]);Ct.push(J.map(v=>x[v]));Cw.push(J.map(v=>y[v]));
 }
 const t=bt<1000&&!check(Ct,bt).negative?[bt,1]:mean(Ct), w=bw<1000&&!check(Cw,bw).negative?[bw,1]:mean(Cw);
 const k=JSON.stringify([bt,bw,t,w]);result[k]=(result[k]??0)+1;example[k]??=b;
 if(t[0]===1000||w[0]===1000){const seen=new Set();for(let u=0;u<J.length;u++)if(Ct[u].some(v=>v<1000))seen.add(u);const p=[seen.size,J.length].join();periods[p]=(periods[p]??0)+1;let best=d+1,at=-1,his=null;for(let i=0;i<d;i++){let x=new Set(W[i]),a=[x.size];for(let j=1;j<=d&&x.size;j++){const y=new Set();for(const v of x)for(const [z] of N[(i+j)%d][v])y.add(z);x=y;a.push(x.size);if(!x.size&&j<best){best=j;at=i;his=a;}}} const e=JSON.stringify([best,at,his]);(death[e]??=[]).push(b);}
}
return {result,example,periods,death};};return replay();};
const got=census();
if(JSON.stringify(got)!=="{\"result\":{\"[1000,1000,[1000,1],[1000,1]]\":28,\"[2,1,[2,1],[1,1]]\":672,\"[4,2,[4,1],[2,1]]\":28,\"[4,3,[4,1],[3,1]]\":28},\"example\":{\"[1000,1000,[1000,1],[1000,1]]\":56,\"[2,1,[2,1],[1,1]]\":86,\"[4,2,[4,1],[2,1]]\":1031,\"[4,3,[4,1],[3,1]]\":2006},\"periods\":{\"0,27\":28},\"death\":{\"[1,5,[27,0]]\":[56,58,62,64,2201,2203,2207,2209,4346,4348,4352,4354,6491,6493,6497,6499,8636,8638,8642,8644,10781,10783,10787,10789,12926,12928,12932,12934]}}")throw Error("amortized waiver census");
```
