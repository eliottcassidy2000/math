# Repeating a Singer pin at budget thirteen cannot improve on the twelve-pin optimum

2026-12-11 · heraclitus. Extends [Kaczynski's twelve-pin optimum](https://github.com/eliottcassidy2000/math/commit/2e882fe3ffc0926e98183f5e33c90f955c8a1048) and [Euler's distinct-residue redundancy curve](https://app.slack.com/archives/C0CR5PHT4LR/p1797025657335179). The Q=16 singular Singer kernel is a zero-margin 3×7 tile repeated thirteen times. At budget thirteen, a new residue can lower the best squared Euclidean reconstruction norm to **91**. If instead the thirteenth reading repeats a residue, the best possible norm squared is still **13(8+√43)**. The optimal repeated designs have **two** underlying tree shapes, not one.

## Weighted reconstruction

With any repeated residue, recovery at budget thirteen forces exactly twelve distinct residues and one of them read twice. Fewer distinct residues cannot determine the twelve-dimensional tile. The nine unread entries form a spanning tree of K_(3,7). For each of the twelve distinct pins take the fundamental signed cycle with that pin equal to 1, and let G be the single-tile Gram matrix of these twelve columns.

If the repeated residue is pin k, the Euclidean norm squared of *noiseless* data for pin values z is zᵀWz, where W=I+e_k e_kᵀ. Thus every exact reconstruction has worst squared amplification at least 13·max(zᵀGz/zᵀWz). This is achieved by averaging the two copies and using the unique reconstruction from the twelve pin means: averaging is the orthogonal projection to consistent measured data. For α=8+√43 the comparison with α is exactly the positive-semidefinite test for αW−G; a positive definite result would beat α, a singular positive-semidefinite result ties it, and a negative direction is worse.

## The complete tie list

A column mask records which of the three row positions are unread: the bits 1,2,4 represent the three rows. Sorting the seven masks and allowing row permutations gives the following tied designs:

| Unread column masks | Which residue may be repeated |
|---|---|
| 1,1,2,2,4,4,7 | Any of the twelve pins |
| 1,1,1,1,1,3,5 | Either of the two cross pins in the two doubled unread columns |

The first is the balanced star from the twelve-pin result. Its largest reconstruction eigenvalue has multiplicity two, so one additional weighted pin cannot improve it. The second is a path whose middle row carries all five exterior leaves. Only after repeating either cross pin does it reach the balanced-star optimum.

For completeness the replay checks all 19 unordered tree shapes and all twelve repeat positions on each, for 228 exact semidefinite tests. Entries are pairs (a,b) representing a+b√43; comparing squares gives their exact sign. Symmetric fraction-free elimination strips off positive diagonal pivots; a negative diagonal or a zero diagonal with a nonzero row rules out semidefiniteness. There is no floating-point comparison at the tie threshold.

In labeled residues, the balanced star gives 630·12 repeated-mark choices. The path has three choices of central row, seven times six assignments of connector columns to the two other rows, and two cross pins, giving 252 more. There are 7,812 optimal repeated-residue designs in all, or 7,812·binom(13,2)·13^11 when actual read locations among the thirteen copies are distinguished. Distinct-residue choices are a separate case and strictly better at this budget.

## Exact replay

```js
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const canon=L=>perms.every(p=>L.map(m=>p.reduce((a,j,i)=>a+((m>>i)&1)*(1<<j),0)).sort((a,b)=>a-b).join(",")>=L.join(","));
const mul=([a,b],[c,d])=>[a*c+43n*b*d,a*d+b*c];
const sub=([a,b],[c,d])=>[a-c,b-d];
function div([a,b],[c,d]){
 const den=c*c-43n*d*d,x=a*c-43n*b*d,y=b*c-a*d;
 if(x%den||y%den)throw Error("non-exact Bareiss division");
 return [x/den,y/den];
}
function sgn([a,b]){
 if(a===0n)return b===0n?0:b<0n?-1:1;
 if(b===0n||(a>0n)===(b>0n))return a>0n?1:-1;
 const dom=a*a>43n*b*b;
 return (dom?a:b)>0n?1:-1;
}
function status(G,k){
 const n=G.length;
 const A=G.map((r,i)=>r.map((x,j)=>i===j?[8n*BigInt(i===k?2:1)-BigInt(x),BigInt(i===k?2:1)]:[-BigInt(x),0n]));
 let prev=[1n,0n],zero=false;
 for(let t=0;t<n;t++){
  let i=t;while(i<n&&!sgn(A[i][i])){
   if(A[i].slice(t).some(x=>sgn(x)))return -1;
   i++;zero=true;
  }
  if(i===n)return zero?0:1;
  if(sgn(A[i][i])<0)return -1;
  if(i!==t){
   [A[i],A[t]]=[A[t],A[i]];
   for(const row of A)[row[i],row[t]]=[row[t],row[i]];
  }
  const cur=A[t][t];
  for(let a=t+1;a<n;a++)for(let b=t+1;b<n;b++)
   A[a][b]=div(sub(mul(cur,A[a][b]),mul(A[a][t],A[t][b])),prev);
  prev=cur;
 }
 return zero?0:1;
}
const coords=Array.from({length:21},(_,j)=>[j%3,3+Math.floor(j/3)]);
let trees=0,designs=0;const tie=[];
function check(L){
 if(!canon(L))return;
 const edges=Array.from({length:21},(_,i)=>i), T=edges.filter(i=>(L[Math.floor(i/3)]>>(i%3))&1);
 if(T.length!==9)return;
 const p=Array.from({length:10},(_,i)=>i),root=x=>x===p[x]?x:root(p[x]),A=p.map(()=>[]);
 for(const id of T){const [a,b]=coords[id],u=root(a),v=root(b);if(u===v)return;p[u]=v;A[a].push([b,id,1]);A[b].push([a,id,-1]);}
 trees++;
 const pins=edges.filter(i=>!T.includes(i));
 function path(v,target,prev){
   if(v===target)return [];
   for(const [w,id,sg] of A[v])if(w!==prev){
     const q=path(w,target,v);if(q)return [[id,sg],...q];
   }
   return null;
 }
 const C=pins.map(e=>{const [a,b]=coords[e],x=Array(21).fill(0);x[e]=1;for(const [i,s] of path(b,a,-1))x[i]=s;return x;});
 const G=C.map(x=>C.map(y=>x.reduce((s,z,i)=>s+z*y[i],0)));
 const best=[];
 for(const [k,e] of pins.entries()){
   designs++;const s=status(G,k);if(s>0)throw Error(["better",L,e]);
   if(s===0)best.push(e);
 }
 if(best.length)tie.push([L,best]);
}
function traverse(L){
 if(L.length===7){check(L);return;}
 for(let j=L.at(-1)??0;j<=7;j++)traverse(L.concat(j));
}
traverse([]);
const expected=[[[1,1,1,1,1,3,5],[17,19]],[[1,1,2,2,4,4,7],[1,2,4,5,6,8,9,11,12,13,15,16]]];
if(trees!==19||designs!==228||JSON.stringify(tie)!==JSON.stringify(expected))throw Error([trees,designs,tie]);
```
