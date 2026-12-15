# Four local divisibility checks certify both 250-gap returns

For the actual 250-gap fixture, fix the ordered residues **modulo 88** at offsets −18…+240 from prime 387096383, and the two outer labels 387095803 and 387101107. Impose strict increase, and exclude divisibility by 3 **only at four raw prime positions**:
```
0, +2, +146, +148.
```
There is no global wheel exclusion at 3 or 5, no exact anchor on either side of the central gap, and no supplied folded height.

This gives 414 raw lifts, with just two depth-229 outputs on ending offsets +211…+240. Exactly 412 lifts have one common cap-two row and marked gap 74 or 162; the two other lifts give precisely the actual row and have marked gap 250. Thus every local cap-four return valid on the actual row also works here, including the **12-cell** and **11-cell** optima from depths 229 and 230. The optional bit G>162 selects the actual row; it is not required for the guard. Both cells and gap choices must be compared jointly, not taken as independent interval bounds.

This is a different resource trade-off from the [two-anchor mod-52 proof](https://github.com/eliottcassidy2000/math/blob/566e959c8e6ab2ced34fdf3f9017dd6b8077deab/research/ramanujan_gilbreath_250_guard_two_endpoints_mod52.md) with uniform checks at 3 and 5, and the [mod-84 / mod-56 proof](https://github.com/eliottcassidy2000/math/blob/96f08a11bdd493b1a36b4f8fb475b2dccec5b90a/research/gilbreath_250_gap_two_anchor_two_returns_20261215.md). The uniform mod-3 version of the present chart keeps only 12 raw lifts. To recover exactly *that set of 12 input lifts*, the uniquely necessary six checks are −2,−1,0,+2,+146,+148: they suffice, and omitting any one even with all other raw checks enforced enlarges the fiber to 18,26,16,20,30 or 24 lifts respectively. Four checks suffice for the folded rows; no lower bound on four is claimed.

## Exact computation

The two anchors and residue word leave three units of 88 to distribute as a nondecreasing lift register. A backwards suffix count skips paths incompatible with divisibility checks, and the forward recursion folds every remaining integer lift. Distinct raw lifts may produce the same entire depth-229 row. Every surviving row is capped at depth 235 in this strip; the same 12/11 stepped guard is inherited because the alternative is already capped at depth 229. The cap from the rest of the shallow prime prefix is separate, and the other integer lifts are not asserted to be prime sequences.

```js
function run(P,k,profiles){
 const left=-18,right=240,D=229,A=P.slice(k+left,k+right+1),N=A.length;
 function lift(M,Q,B,cap=100000,J=null){
  const r=[A[0]];for(let j=1;j<N;j++)r.push(r.at(-1)+1+(A[j]-A[j-1]-1)%M);
  const K=(A.at(-1)-r.at(-1))/M,E=new Set(B.map(x=>x-left));
  const may=(j,k)=>(!J||!J.includes(j+left)||(r[j]+M*k)%3!==0)&&!Q.some(p=>(r[j]+M*k)%p===0)&&(!E.has(j)||r[j]+M*k===A[j]);
  const can=Array.from({length:N},()=>new Float64Array(K+1));can[N-1][K]=1;
  for(let j=N-2;j>=0;j--)for(let k=K,b=0;k>=0;k--){
   b=Math.min(cap+1,b+can[j+1][k]);if(may(j,k))can[j][k]=b;}
  function* visit(j,k,S){
   if(j===N){yield S.slice();return;}
   for(let t=k;t<=K;t++)if(can[j][t]){
    S.push(r[j]+M*t);yield*visit(j+1,t,S);S.pop();}
  }
  return {count:can[0][0],gen:()=>visit(1,0,[A[0]])};
 }
 const f=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 const fold=X=>{const x=Int32Array.from(X);for(let d=0;d<D;d++)for(let j=0;j<N-d-1;j++)x[j]=Math.abs(x[j+1]-x[j]);return Array.from(x.slice(0,N-D));};
 function marks(x){
  const S={};for(let j=0;j<=17&&x.length;j++,x=f(x))x.forEach((v,i)=>{if(v>4)S[left+D+j+i]=j+1;});
  return S;
 }
 function opt(z,d){
 const R=Object.entries(z).flatMap(([i,t])=>t>d?[[+i,t-d]]:[]).sort((a,b)=>a[0]-b[0]);
 const dp=[0],plans=[[]];for(let j=1;j<=R.length;j++){let m=0,b=Infinity,w;for(let i=j-1;i>=0;i--){m=Math.max(m,R[i][1]);let h=dp[i]+R[j-1][0]-R[i][0]+1+m;if(h<b){b=h;w=[...plans[i],[R[i][0],R[j-1][0],m]];}}dp.push(b);plans.push(w);}return[dp.at(-1),plans.at(-1)];
 }
 const actual=marks(fold(A)),out=[];
 for(const [M,Q,B,cap=20000,J=null] of profiles){
  const {count,gen}=lift(M,Q,B,cap,J);
  if(count>cap){out.push({M,Q,B,count:"too many"});continue;}
  const rows=new Map(), S={};
  for(const x of gen()){
   const y=fold(x),key=y.join();let z=rows.get(key);
   if(!z){z={n:0,h:marks(y),Y:y,g:new Set()};rows.set(key,z);}
   z.n++;z.g.add(x[-left]-x[-left-1]);
  }
  for(const {h} of rows.values())for(const [i,t] of Object.entries(h))S[i]=Math.max(S[i]??0,t);
  out.push({M,Q,B,J,count,rows:rows.size,entry:[opt(S,0),opt(S,1)],same:JSON.stringify(actual)===JSON.stringify(S),S,classes:[...rows.values()].map(z=>({n:z.n,max:Math.max(...z.Y),g:[...z.g].sort((a,b)=>a-b),hot:z.h}))});
 }
 return {actual,actualOpt:[opt(actual,0),opt(actual,1)],out};
}
const U=387096383,L=U-18000,R=U+130000,mark=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)mark[j-L]=1;
const P=Array.from(mark).flatMap((x,i)=>x?[]:[L+i]),k=P.indexOf(U);
if(P[k-1]!==387096133||P[k-18]!==387095803||P[k+240]!==387101107)throw Error("anchors");
const short=[0,2,146,148], S=[-2,-1,0,2,146,148];
const all=Array.from({length:257},(_,i)=>i-17);
const checks=[[88,[],[],5000,short],[88,[],[],5000,S],[88,[3],[],5000,null],
 ...S.map(j=>[88,[],[],5000,all.filter(i=>i!==j)])];
const z=run(P,k,checks),info=z.out;
if(info.slice(0,3).map(x=>x.count).join()!=="414,12,12"||
   info.slice(3).map(x=>x.count).join()!=="18,26,16,20,30,24")throw Error("counts");
if(!info.slice(0,3).every(x=>x.rows===2&&x.same&&x.entry[0][0]===12&&x.entry[1][0]===11))throw Error("guard");
if(JSON.stringify(info[0].classes.map(({n,max,g})=>[n,max,g]))!=="[[412,2,[74,162]],[2,10,[250]]]")throw Error("classes");
```
