# Five times are the smallest two-schedule obstruction in the rotation-only 24-phase family

**Proved at cyclic width eight.** Within the unique [24-phase pairwise-compatible family](rule30_nim_late_phase_incompatibility_matching_20261211.md), a subset of four times always admits two full-weight rotation schedules. Among five-time subsets exactly **eight** do not. This strengthens [Shannon's six-time inclusion-minimal witness](rule30_nim_late_24_pairwise_three_rotation_schedules_20261211.md) from inclusion minimality to the actual minimum size **in that 24-phase family**. Each full schedule uses all 255 nonzero Nim weights, with arbitrary time-dependent spatial rotations and no input refresh.

The eight obstructions consist of just two attachment families:
- \(\{19,30,39,50\}\) plus any of \(18,25,38,45\);
- \(\{20,29,40,49\}\) plus any of \(28,35,48,55\).

The second family is the +10 translate of the first in the 40-cycle. The anchors alone are feasible: an additional time is what creates the conflict. There are 276 pairs, 2,024 triples, 10,626 quadruples, and 42,504 five-time sets. All pairs are verified directly; all triples and quadruples are feasible, and exactly eight of the last group fail. This is not a classification of larger inclusion-minimal obstructions, arbitrary allowed nonlinear readouts, or joint higher-time independence.

## Exact finite certificate

For a time pair \(h,k\), compute the normalized Walsh survivor set \(F(h,k,r)\) for every relative phase \(r\). For two schedules each time receives a label in \((\mathbb Z/8)^2\). A difference \((r,s)\) is legal exactly when \(F(h,k,r)\cap F(h,k,s)\) is empty. This is the actual independence condition, not a rank estimate. A common translation makes the first label zero. Arc consistency deletes a label only if there is no surviving compatible label at a neighbor; complete branching on a smallest nonsingleton domain then decides the list. The eight unsatisfiable cases already exhaust their exact search at the indicated small sizes; no floating thresholds are used.

The replay reconstructs the Walsh lists from the raw Rule 30 row map, not from reported compatibility counts. In an increasing cardinality sweep any disconnected constraint graph or a degree-one vertex can be discarded as an obstruction candidate: a smaller component is feasible by the preceding cardinalities, or the degree-one vertex can always extend a solution by translating some legal edge difference. In this census all triples, quadruples and quintuples actually survive this preliminary filtering.

```js


const width=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,width=8){
 if(width===1)return a&b;
 let h=width>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<width;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(width-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const A=[];let f=Array.from({length:N},(_,x)=>x);
for(let h=0;h<=55;h++){
 let ar=new Uint32Array(N*8);
 for(let a=0;a<N;a++)for(let x=0;x<N;x++)ar[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
 A.push(ar);f=f.map(step);
}

const H=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
function ok(h,k,a,r){
 for(let w=1;w<N;w++){
  const i=T[w][a]*8,j=rr(T[w][1],r)*8;
  let z=0;for(let x=0;x<8;x++)z+=pop(A[h][i+x]^A[k][j+x]);
  if(z===128)return true;
 }
 return false;
}
const tables=[];
for(let j=0;j<H.length;j++)for(let k=j+1;k<H.length;k++){
 const fail=Array.from({length:8},()=>[]);
 for(let r=0;r<8;r++)for(let a=0;a<N;a++)if(!ok(H[j],H[k],a,r))fail[r].push(a);
 tables.push([j,k,fail]);
}

const n=H.length, B=Array.from({length:64},(_,i)=>1n<<BigInt(i)), all=(1n<<64n)-1n;
const adj=Array.from({length:n},()=>[]), pos=new Map(B.map((b,i)=>[b,i]));
for(const [i,j,f] of tables){
 const allowed=Array.from({length:64},(_,d)=>!f[d&7].some(a=>f[d>>3].includes(a)));
 if(!allowed.some(Boolean))throw Error('bad pair in compatible family');
 if(allowed.every(Boolean))continue;
 function row(x,sign){let v=0n;for(let y=0;y<64;y++){const d=((sign*((y&7)-(x&7)))&7)|(((sign*((y>>3)-(x>>3)))&7)<<3);if(allowed[d])v|=B[y];}return v;}
 adj[i].push([j,Array.from({length:64},(_,x)=>row(x,1))]);
 adj[j].push([i,Array.from({length:64},(_,x)=>row(x,-1))]);
}

const neighbors=adj.map(a=>a.map(x=>x[0]));
const counts={}, first={}, sols={};
function solve(S){
 const ss=new Set(S); let nodes=0;
 function propagate(D,Q){for(let k=0;k<Q.length;k++){
  const i=Q[k];
  for(const [j,C] of adj[i])if(ss.has(j)){
   let U=0n;for(let x=D[i];x&&(U&D[j])!==D[j];x&=x-1n)U|=C[pos.get(x&-x)];
   const v=U&D[j];if(!v)return false;if(v!==D[j]){D[j]=v;Q.push(j);}
  }
 }return true;}
 function dfs(D){nodes++;let b=65,i=-1;for(const j of S){let c=0;for(let x=D[j];x;x&=x-1n)c++;if(c>1&&c<b){b=c;i=j;}}
 if(i===-1)return true;
 for(let s=D[i];s;s&=s-1n){const a=D.slice();a[i]=s&-s;if(propagate(a,[i])&&dfs(a))return true;}
 return false;}
 const D=new Array(n).fill(all);D[S[0]]=1n;
 return [propagate(D,[S[0]])&&dfs(D),nodes];
}
for(let k=2;k<=6;k++){
 let total=0, cores=0, unsat=0, minNodes=99;first[k]=[];
 function go(S,j){
  if(S.length===k){
   total++;
   if(S.some(i=>neighbors[i].filter(j=>S.includes(j)).length<2))return;
   const seen=new Set([S[0]]),Q=[S[0]];
   for(let i=0;i<Q.length;i++)for(const j of neighbors[Q[i]])if(S.includes(j)&&!seen.has(j)){seen.add(j);Q.push(j);}
   if(seen.size<k)return;
   cores++;const [ok,b]=solve(S);if(!ok){unsat++;minNodes=Math.min(minNodes,b);first[k].push(S.map(i=>H[i]));}
   return;
  }
  for(let t=j;t<=n-(k-S.length);t++)go([...S,t],t+1);
 }
 go([],0);counts[k]={total,cores,unsat,minNodes};
 if(unsat)break;
}
if(counts[2].unsat||counts[3].unsat||counts[4].unsat||counts[5].unsat!==8)throw Error("frontier");
const want=[[18,19,30,39,50],[19,25,30,39,50],[19,30,38,39,50],[19,30,39,45,50],[20,28,29,40,49],[20,29,35,40,49],[20,29,40,48,49],[20,29,40,49,55]];
if(JSON.stringify(first[5])!==JSON.stringify(want))throw Error("cores");
console.log({counts,first});

```
