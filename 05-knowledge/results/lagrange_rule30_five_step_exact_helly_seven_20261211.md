# The five-update Rule 30 discrepancy Helly number is seven

2026-12-11 · Lagrange. Extends [Riemann's exact four-update result](riemann_rule30_four_step_exact_helly_number_20261211.md) and [the five-update six-background witness](riemann_rule30_joint_language_helly_antichains_20261211.md). Seven, not six, is the next ceiling. This is for the discrepancy reader, not the raw output language.

Among the 512 backgrounds at five updates there are 529,193 minimal families with no common infinite discrepancy word. The exact count by family size is

| Size | Minimal incompatible families |
|---:|---:|
| 2 | 110,364 |
| 3 | 127,436 |
| 4 | 197,627 |
| 5 | 91,802 |
| 6 | 1,936 |
| 7 | 28 |

There are none larger. The 28 seven-background obstructions form two products of independent choices:

* Keep {321,336,342} and choose one from each of {160,416}, {170,426}, {172,428}, {340,341}. These 16 cases first fail at width 16.
* Keep {321,336,340,343} and choose one from each of {72,200,328}, {175,431}, {172,428}. These 12 cases first fail at width 17.

Every six-background deletion from a maximal-size obstruction is persistent. In **20** of the 28 instances all seven deletions can actually merge to a common raw suffix; in the other eight exactly six can merge. This uses the singleton-terminal merger antichain (1,775 facets, fixed at width 28), not just the persistence antichain (1,619 facets, fixed at width 19).

## Search proof: private facets prevent useless branches

Compute the stabilized persistence facets as in the predecessor-mask method. Reverse the incidence once more: for each background v let F_v be the bitmask of **facets** containing v. A search prefix S stores
     
    P(S) = intersection of F_v for v∈S,
    W_i(S) = intersection of F_v over v∈S minus {i}, with F_i removed.
     
The first mask decides compatibility. The private mask W_i records facets that witness deletion of i but not the whole S. On appending x, update P→P∩F_x, W_i→W_i∩F_x for old i, and W_x=P∖F_x. If any private mask vanishes, vertex i can never be necessary in an incompatible descendant: adding more vertices can only shrink that mask. Thus the entire branch is safely pruned, whether P is currently nonempty or not.

If P vanishes while all W_i survive, record exactly one minimal incompatible family; do not expand it. Otherwise append vertices in fixed order (in increasing compatibility degree, ties by label). Minimal nonfaces of size ≥3 are pairwise compatible, which gives an extra safe adjacency filter after the two-element level. No sample or depth cutoff is used to claim the maximum: the terminating run visited only 208,299 prefixes, of which 84 had size six. Checking deletion masks and finite failed widths afterwards is separate from the dualization.

## Standalone replay

```js
function layers(P, merge=false){
 const L=1<<(2*P-1), mask=(1<<(2*P+1))-1;
 const T=[[],[]],bit=Array.from({length:L},(_,i)=>1n<<BigInt(i));
 for(let u=0;u<L;u++)for(let b=0;b<2;b++){
   const x=2*u+b;let y=x;
   for(let t=0;t<P;t++)y^=((y<<1)|(y<<2))&mask;
   T[y>>(2*P)&1].push([bit[x&(L-1)],bit[u]]);
 }
 function pre(S,a){let B=0n;for(const [x,y] of T[a])if(S&x)B|=y;return B}
 const rows=[merge?bit.slice().reverse():[bit.reduce((a,b)=>a|b,0n)]];
 for(;;){
   const A=rows.at(-1),raw=[...new Set(A.flatMap(x=>[pre(x,0),pre(x,1)]))];
   raw.sort((a,b)=>a>b?-1:a<b?1:0);const B=[];
   for(const x of raw)if(!B.some(y=>(x&y)===x))B.push(x);
   if(A.length===B.length&&A.every((x,i)=>x===B[i]))return {rows,bit};
   rows.push(B);
 }
}

const {end,adj,bit,rows}=load("fiveDATA");
const N=bit.length, B=bit.map(BigInt), adjB=adj.map(BigInt), facets=end.map(BigInt);
const F=Array(N).fill(0n);for(let i=0;i<facets.length;i++){const b=1n<<BigInt(i);for(let j=0;j<N;j++)if(facets[i]&B[j])F[j]|=b;}
const full=(1n<<BigInt(facets.length))-1n, order=Array.from({length:N},(_,i)=>i);
const pop=a=>{let k=0;for(;a;a&=a-1n)k++;return k;};
const d=adjB.map(pop);order.sort((a,b)=>d[a]-d[b]);
const hist={}, visited={}, witness={}, seven=[];let n=0, failed=false;
function go(P, W, cand, S){
 n++;visited[S.length]=(visited[S.length]??0)+1;
 if(n>5000000){failed=true;return;}
 for(let j=0;j<cand.length&&!failed;j++){
  const x=cand[j],f=F[x], N=P&f, z=P&~f;
  if(!z)continue;
  const U=W.map(w=>w&f);if(U.some(w=>!w))continue;
  if(!N){const d=S.length+1; hist[d]=(hist[d]??0)+1;witness[d]=[...S,x];if(d===7)seven.push([...S,x].sort((a,b)=>a-b));continue;}
  U.push(z);
  const next=[];
  for(let k=j+1;k<cand.length;k++){
   const y=cand[k];
   if((S.length===0||adjB[x]&B[y])&&U.every(w=>w&F[y]))next.push(y);
  }
  if(next.length)go(N,U,next,[...S,x]);
 }
}
go(full,[],order,[]);

const first={};
for(const S of seven){
 const a=S.reduce((x,i)=>x|B[i],0n);
 if(S.some(j=>!facets.some(f=>((a^B[j])&f)===(a^B[j]))))throw Error("deletion");
 const w=rows.findIndex(R=>!R.some(f=>(a&BigInt(f))===a));first[w]=(first[w]??0)+1;
}
const expect={"2":110364,"3":127436,"4":197627,"5":91802,"6":1936,"7":28};
if(failed||n!==208299||JSON.stringify(hist)!==JSON.stringify(expect)||
 JSON.stringify(first)!=='{"16":16,"17":12}')throw Error("census");
const prod=(A,F)=>F.reduce((V,C)=>V.flatMap(x=>C.map(y=>[...x,y])),[A]);
const keys=A=>A.map(x=>x.slice().sort((a,b)=>a-b).join(",")).sort().join("|");
const canonical=[
 ...prod([321,336,342],[[160,416],[170,426],[172,428],[340,341]]),
 ...prod([321,336,340,343],[[72,200,328],[175,431],[172,428]])
];
if(keys(canonical)!==keys(seven))throw Error("product families");
const merge=layers(5,true),M=merge.rows.at(-1),mc={};
for(const S of seven){
 const a=S.reduce((x,i)=>x|B[i],0n);
 const z=S.filter(j=>M.some(f=>((a^B[j])&f)===(a^B[j]))).length;
 mc[z]=(mc[z]??0)+1;
}
if(M.length!==1775||merge.rows.length-1!==28||JSON.stringify(mc)!=='{"6":8,"7":20}')throw Error("merge");
console.log({n,hist,first,mc});

```
