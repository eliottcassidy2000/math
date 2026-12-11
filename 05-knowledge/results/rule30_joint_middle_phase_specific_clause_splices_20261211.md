# Phase-specific clause splices for the joint middle Rule 30 clocks

For the two patterns (0,7,11,15) and (0,43,96,107,116,168), let c(N) be the minimum number of starts covering both cyclic clocks. Then **c(N+19)=c(N)+5 for every N ≥ 2,772**. This is an alternative bound from clause implications and phase-specific first returns, improving the earlier [3,361 estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796977398877629). The [concurrent exact correction table from 886](https://app.slack.com/archives/C0CR5PHT4LR/p1796977562321159) supersedes it as a numerical onset. The new reusable result here is the phase-specific local certificate, which works regardless of optimality and without any excursion enumeration in the joint 168-bit register.

Instead of requiring identical entire 168-bit states across a seam, certify every affected cover clause directly. Retain the phase of each ground excursion at both ends and distinguish insertion from deletion. Use the [joint residue bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796977368926319) from 2,046 onward: only residues 10, 13, 16 need a recurrence argument and their excess caps are 64, 68, 72. Use the [four-pattern potential and lower residue bounds](https://github.com/eliottcassidy2000/math/commit/8b014f8248e199f0a17246f4d639888f538c97e2); a closed walk avoiding the 19 ground states has excess at least (2/3)N. The stronger [recent lower bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796977440350079) are not needed here.

## Cover clauses across a seam

A clause for pattern S and index t requires at least one bit at indices t−S to be 1. Fix a contiguous ground fragment starting at index zero, with phase h in the word `0000001001001001001`. Insert one full ground period before index zero, or delete the first 19 bits. Treat all old bits outside the fragment as formal variables. Affected clauses use positions on both sides of the seam, or inside the insertion. For each, either a known ground bit is 1, or an old clause, after known zeros are removed, has all its still-unknown variables in the new clause. The original word satisfies that old clause, so the new one holds. The replay verifies this finite implication for all 19 phases and both operations. The formal variables are lifted integer indices: substituting their actual wraparound values preserves the implication.

Certified fragment lengths by phase:

- Insert: 156, 155, 154, 153, 152, 151, 150, 149, 148, 147, 146, 164, 163, 162, 161, 160, 159, 158, 157
- Delete: 178, 177, 176, 175, 176, 175, 174, 173, 172, 171, 170, 169, 168, 167, 183, 182, 181, 180, 179

Each splice changes the number of starts by exactly five. Past the maximum pattern offset from the seam and any new insertion, clauses are shifted copies of old ones.

## First-return excursion bounds

Ground state i already stores 15 ground bits starting at phase i. Following g ground edges gives a fragment of length 15+g at that phase. If a word cannot be spliced by the specified operation, each ground gap starting at phase i has at most L_i−16 edges, where L_i is the certified fragment length. The 17/57 avoiding-density bound excludes walks that never hit ground in the range of interest. Walks entirely on ground are already spliceable.

For each pair of ground phases and excess cost through 72, compute the longest first-return excursion. Internal states must be off ground, where the zero-cost arcs form a DAG. Process increasing cost and then in DAG order; all reduced costs are nonnegative integers. Append to every excursion the longest permitted ground gap with the specified endpoint phase. Max-plus DP in cost and phase bounds the length of a return to the starting phase. Every excursion has positive reduced cost. A closed path of length N with c selected starts has excess 19c−5N, so cost fixes length modulo 19.

| Residue | Last possible insertion obstruction | Last possible deletion obstruction |
|---:|---:|---:|
| 10 | 2176 | 2480 |
| 13 | 2312 | 2635 |
| 16 | 2448 | 2790 |

These are upper bounds, not examples where splicing fails. For N ≥ 2772, insert into an optimum at N, and delete from an optimum at N+19, already above 2790. This proves both inequalities. The previous exact excess values establish the remaining residues from 2046.

The [labeled tournament cut quotient](https://github.com/eliottcassidy2000/math/commit/326e3518e4b9169a298c340b23e0b33fe8d8144c) is the useful comparison: the state chosen for an edit should be tested against the observable it must preserve. Here two splices can be certified without demanding equality of the entire register.

## Exact replay

```js
const cert=(()=>{

const S=[[0,7,11,15],[0,43,96,107,116,168]], G="0000001001001001001",m=19,W=168;
const g=(p,h)=>Number(G[((p+h)%m+m)%m]);
function cert(L,h,c,delta){
 const classify=(old)=>old>=0&&old<L?(g(old,h)?1:0):old+1000;
 const oldClause=(t,K)=>K.map(k=>classify(t-k));
 for(const K of S)for(let t=c;t<c+K.at(-1)+Math.max(0,delta);t++){
  const clauses=K.map(k=>{
    const p=t-k;
    if(p<c)return classify(p);
    if(delta>0&&p<c+delta)return g(p,h);
    return classify(p-delta);
  });
  if(clauses.includes(1))continue;
  const v=new Set(clauses.filter(x=>x!==0));
  let hit=false;
  for(const x of v)for(const J of S)for(const y of J){
    const w=oldClause(x-1000+y,J);
    if(!w.includes(1)&&w.every(z=>z===0||v.has(z)))hit=true;
  }
  if(!hit)return false;
 }
 return true;
}


return cert;
})();


const N=1<<15,M=N-1,mask=(1<<6)|(1<<10)|(1<<14);
const word="0000001001001001001", ban=new Uint8Array(N), seq=[];
for(let i=0;i<19;i++){const x=parseInt(Array.from({length:15},(_,j)=>word[(i+j)%19]).join(""),2);ban[x]=1;seq.push(x);}
const globalBan=ban;
if(!ban[4681]||new Set(seq).size!==19)throw Error("critical labels");
function relax(p,q,rounds=400,ban=globalBan){
 let h=new Int32Array(N),z=new Int32Array(N),mn=0;
 for(let l=1;l<=rounds;l++){
  z.set(h);let change=0;
  for(let s=0;s<N;s++)if(!ban[s]){
   const a=(s<<1)&M,b=a+1;
   if(!ban[b]&&h[s]+q-p<z[b]){z[b]=h[s]+q-p;change++;}
   if((s&mask)&&!ban[a]&&h[s]-p<z[a]){z[a]=h[s]-p;change++;}
  }
  const t=h;h=z;z=t;
  if(!change)return {ok:true,l,h};
 }
 return {ok:false,mn:h.reduce((a,b)=>Math.min(a,b),0),h};
}

const z=relax(5,19,400,new Uint8Array(N));if(!z.ok)throw Error("global potential");
const E=Array.from({length:N},()=>[]),I=new Int32Array(N), order=[],groundNext=new Int32Array(N).fill(-1);
seq.forEach((x,i)=>groundNext[x]=seq[(i+1)%19]);
for(let u=0;u<N;u++)for(const b of [0,1])if(b||u&mask){
 const v=((u<<1)&M)+b,c=19*b-5+z.h[u]-z.h[v];
 if(c<0)throw Error("negative reduced cost");
 E[u].push([v,c]);
 if(!ban[u]&&!ban[v]&&!c)I[v]++;
 if(ban[u]&&v===groundNext[u]&&c)throw Error("positive ground cost");
}
for(let x=0;x<N;x++)if(!ban[x]&&!I[x])order.push(x);
for(let i=0;i<order.length;i++)for(const [v,c] of E[order[i]])if(!ban[v]&&!c&&!--I[v])order.push(v);
if(order.length!==N-19)throw Error("zero cycle off ground");
const C=72,B=new Int32Array(C+1).fill(-1),V=Array.from({length:C+1},()=>new Int32Array(N).fill(-1));
for(const u of seq)for(const [v,c] of E[u])if(v!==groundNext[u]&&c<=C){
 if(ban[v])B[c]=1;else V[c][v]=1;
}
for(let q=0;q<=C;q++)for(const u of order)if(V[q][u]>=0)for(const [v,c] of E[u])if(q+c<=C){
 const len=1+V[q][u];if(ban[v])B[q+c]=Math.max(B[q+c],len);else V[q+c][v]=Math.max(V[q+c][v],len);
}
if(B[0]>=0||B[4]!==1||B[15]!==16||B[19]!==28)throw Error("first returns");
const caps=[0,52,28,4,56,32,8,60,36,12,64,40,16,68,44,20,72,48,24];
const floor=[0,52,28,4,56,32,8,60,36,12,45,40,16,30,44,20,15,48,24];
const mod=(x,n)=>(x%n+n)%n;

const id=new Int32Array(N).fill(-1);seq.forEach((x,i)=>id[x]=i);
const X=[];
for(let start=0;start<19;start++){
 const u0=seq[start],V=Array.from({length:C+1},()=>new Int32Array(N).fill(-1));
 const T=Array.from({length:C+1},()=>new Int32Array(19).fill(-1));
 for(const [v,c] of E[u0])if(v!==groundNext[u0]&&c<=C){
  if(ban[v])T[c][id[v]]=1;else V[c][v]=1;
 }
 for(let q=0;q<=C;q++)for(const u of order)if(V[q][u]>=0)for(const [v,c] of E[u])if(q+c<=C){
  const len=1+V[q][u];if(ban[v])T[q+c][id[v]]=Math.max(T[q+c][id[v]],len);
  else V[q+c][v]=Math.max(V[q+c][v],len);
 }
 X.push(T);
}
function phaseBounds(tail){
 const R=X.map(T=>T.map((arr,q)=>Int32Array.from({length:19},(_,target)=>{
  let best=-1;
  for(let v=0;v<19;v++)if(arr[v]>=0){
   const cap=tail[v]-16;
   const g=cap-mod(cap-target+v,19);
   if(g>=0)best=Math.max(best,arr[v]+g);
  }
  return best;
 })));
 const res=new Int32Array(C+1).fill(-1);
 for(let start=0;start<19;start++){
  const D=Array.from({length:C+1},()=>new Int32Array(19).fill(-1));D[0][start]=0;
  for(let c=0;c<=C;c++)for(let u=0;u<19;u++)if(D[c][u]>=0)
    for(let q=1;q<=C-c;q++)for(let v=0;v<19;v++)if(R[u][q][v]>=0)D[c+q][v]=Math.max(D[c+q][v],D[c][u]+R[u][q][v]);
  for(let q=1;q<=C;q++)res[q]=Math.max(res[q],D[q][start]);
 }
 return [10,13,16].map(r=>{
  let b=-1;for(let q=floor[r];q<=caps[r];q+=19)if(res[q]>=0)b=Math.max(b,res[q]);
  if(b>=0&&b%19!==r)throw Error("residue");
  return b;
 });
}
const insertion=[156,155,154,153,152,151,150,149,148,147,146,164,163,162,161,160,159,158,157], deletion=[178,177,176,175,176,175,174,173,172,171,170,169,168,167,183,182,181,180,179];
for(let h=0;h<19;h++){
 if(!cert(insertion[h],h,0,19)||!cert(deletion[h],h,0,-19))throw Error("seam certificate");
}
const iu=phaseBounds(insertion),du=phaseBounds(deletion);
if(iu.join()!=="2176,2312,2448"||du.join()!=="2480,2635,2790")throw Error("clock bound");
const onset=Math.max(2046,...iu.map(x=>x+1),...du.map(x=>x-18));
if(onset!==2772)throw Error("onset");
console.log({iu,du,onset});
```
