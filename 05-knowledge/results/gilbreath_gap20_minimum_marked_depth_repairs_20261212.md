# Minimal present-site marks for the gap-20 binary cutoff

Hardy's [marked census](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) has sharp cutoff 24 over the 3,711 inclusion-maximal completions, and 16 over the 31 completions of size 200. The terminal late defect can be removed **without giving up a single size-200 completion**. One compulsory present site lowers the cutoff to 19, two to 18, and three to 16. All offsets below are half-offsets.

* The four optimal single-site choices are 267, 275, 393, and 599. Only 267 and 275 lie on Hardy's terminal local defect window; 393 and 599 repair the same cutoff by removing the admissible completions that could contain that window.
* The unique two-site choice reaching depth 18 while retaining all 31 is {393,555}. Neither site sits on the final window.
* There are seven three-site choices reaching depth 16 while retaining all 31: {38,275,389}, {38,275,555}, {180,275,555}, {275,393,555}, {275,464,555}, {393,453,555}, {393,542,555}. The first leaves 1,582 of the 3,711 completions. No such intervention can reach depth 15, because it must keep the one size-200 completion with depth 16.

The cost changes if only at least one size-200 completion must survive. Here is the full cost curve (a blank denotes impossibility).

| Guaranteed cutoff | Minimum marks, keep ≥1 full-size | Minimum marks, keep all full-size |
|---|---:|---:|
| 24 | 0 | 0 |
| 19–23 | 1 | 1 |
| 18 | 2 | 2 |
| 16–17 | 3 | 3 |
| 15 | 4 | — |
| 14 | 6 | — |
| 13 | 7 | — |
| 12 or less | — | — |

For instance {18,32,50,270,275,480,620} reaches 13, retaining 36 completions, five of full size. This solves a compulsory-present-site control problem for the specified residue model. It neither asserts actual prime tuples nor a gap-20 cutoff outside the model.

## Reduction to finite hitting sets

Write each completion by its omitted set B within the 208-site envelope. A present-site mark M preserves that completion exactly when M and B are disjoint. For each base, augmenting the marked base by M does not create new maximal completions: an extendible set containing M is contained in a previously maximal completion which still contains M. Therefore a cutoff d holds exactly when M hits each omitted set with entry depth above d. With the preserve-all requirement, first intersect each bad omission set with the intersection of the 31 size-200 boards. Then delete duplicates and supersets from the hitting constraints. With the preserve-some requirement, additionally track the list of size-200 boards of allowed depth disjoint from M.

For example at depth 19 the preserve-all constraints collapse to the one set {267,275,393,599}. At depth 16, just seven inclusion-minimal obstructions remain:

    {275,393}
    {38,320,555}
    {38,180,393,464}
    {275,453,542,665}
    {93,164,389,555,590}
    {89,275,453,542,620}
    {89,263,389,530,555,620}

A search branches on the elements of an uncovered constraint. This is exhaustive: any solution chooses at least one of them. One can prune when disjoint uncovered constraints outnumber the marks left, or when the last compatible full-size board is lost. This is a mark count, not a prime guard count or an optimization of the CRT period.

## Replay

The envelope, omitted-set enumeration, and original six bases in the first part are adapted from Hardy's linked code. The remaining part computes exact binary depths and solves the two mark problems, then lists the irredundant preserve-all constraints and all optimal marks for the main three cutoffs. Both searches are exact; no relaxed optimizer is used.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const pools=[new Set(),new Set(),new Set(),new Set()],sizes=[];
function yes(c,msg){if(!c)throw Error(msg);}
function holes(S,p){const seen=new Set(S.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));}
function row(S){const a=S.slice(1).map((v,i)=>v-S[i]);let l=a.length;for(let d=0;d<122;d++,l--)for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);return a.slice(0,l);}
const occ=S=>Q.filter(p=>p>2&&p<=S.length).every(p=>holes(S,p).length);
function pack(xs){return xs.reduce((m,x)=>m|(1n<<BigInt(x)),0n);}
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
let U,all;
for(let k=0;k<B.length;k++){
 const S=B[k];yes(S.length===124&&row(S)[0]===7&&occ(S),"boundary");
 const cuts=Q.filter(p=>p>2&&p<=125).map(p=>[p,holes(S,p)]).filter(([,H])=>H.length===1).map(([p,H])=>[p,H[0]]);
 yes(same(cuts,force),"forced classes");
 const E=Array.from({length:738},(_,x)=>x).filter(x=>cuts.every(([p,r])=>x%p!==r));
 if(k===0){U=E;all=pack(U);}else yes(same(U,E),"single-site envelope");
 const C=U.filter(x=>!S.includes(x));yes(U.length===208&&C.length===84,"universe sizes");
 const P=Q.filter(p=>p>2&&p<=208).map(p=>[p,holes(S,p).map(r=>C.filter(x=>x%p===r))]);
 yes(P.every(([,A])=>A.length),"base admissibility");
 const active=P.filter(([,A])=>A.every(r=>r.length));
 yes(same(active.map(([p])=>p),[47,59,61,71,83,89]),"active primes");
 const pairTest=active.filter(([,A])=>A.length===2);yes(pairTest.length===1&&pairTest[0][0]===47,"pair-only prime");
 const guard=active.map(([,A])=>A.map(pack)),seen=new Set();
 function go(i,m){if(i===guard.length){seen.add(m);return;}for(const x of guard[i])go(i+1,m|x);}
 go(0,0n);
 const o=[...seen].map(m=>[pop(m),m]).sort((a,b)=>a[0]-b[0]),M=[];
 for(const [n,m] of o) {
  if(!M.some(p=>(p&m)===p)){M.push(m);pools[0].add(m);}
  for(let target=8;target<=9;target++){
   if(n===target)pools[1+target-8].add(m);
   if(n===target-1)for(const x of C){const bit=1n<<BigInt(x);if(!(m&bit))pools[1+target-8].add(m|bit);}
  }
 }
 sizes.push([o.length,M.length]);
}
const rec=[...pools[0]].map(m=>{const a=U.filter(x=>!(m>>BigInt(x)&1n)).map((x,i,A)=>i?x-A[i-1]:0).slice(1);let l=a.length,d=0;while(a.slice(0,l).some(v=>v>1)){for(let j=0;j<l-1;j++)a[j]=Math.abs(a[j]-a[j+1]);l--;d++;}return [m,d,pop(m)];});
console.log((()=>{

const marked=(bound,mode)=>{
 const top=rec.filter(r=>r[2]===8).map(r=>r[0]);
 const good=rec.filter(r=>r[1]<=bound&&(mode==="any"||r[2]===8)).map(r=>r[0]);
 if(!good.length)return null;
 let avail=all; if(mode==="all")for(const b of top)avail&=~b;
 const bad=[...new Set(rec.filter(r=>r[1]>bound).map(r=>r[0]&avail))].sort((a,b)=>pop(a)-pop(b));
 if(bad[0]===0n)return null;
 const cl=[];for(const b of bad)if(!cl.some(c=>(b&c)===c))cl.push(b);
 let visits=0;
 function find(left,M,keep,next,failed){
   visits++;if(!keep.length)return null;
   if(!next.length)return M;
   if(left===0)return null;
   if(failed.has(M))return null;
   let seen=0n,k=0;for(const b of next)if(!(seen&b)){seen|=b;if(++k>left){failed.add(M);return null;}}
   for(let row=next[0];row;row&=row-1n){
     const q=row&-row,got=find(left-1,M|q,keep.filter(b=>!(b&q)),next.filter(b=>!(b&q)),failed);
     if(got!==null)return got;
   }
   failed.add(M);return null;
 }
 for(let k=0;k<=25;k++){const m=find(k,0n,good,cl,new Set());if(m!==null)return [k,U.filter(x=>m>>BigInt(x)&1n),rec.filter(([b])=>!(b&m)).length,top.filter(b=>!(b&m)).length,cl.length,visits];}
 return "stopped";
};
const out={};for(let d of [24,23,22,21,20,19,18,17,16,15,14,13,12])out[d]=[marked(d,"some"),marked(d,"all")];return out;
})());
console.log((()=>{

const best={};
for(const [d,k] of [[19,1],[18,2],[16,3]]){
 const top=rec.filter(r=>r[2]===8).map(r=>r[0]);let avail=all;for(const b of top)avail&=~b;
 const cs=[...new Set(rec.filter(r=>r[1]>d).map(r=>r[0]&avail))].sort((a,b)=>pop(a)-pop(b));
 const cl=[];for(const b of cs)if(!cl.some(c=>(c&b)===c))cl.push(b);
 const sol=new Set();
 function walk(m,left){
  const row=cl.find(b=>!(b&m));
  if(row===undefined){sol.add(m);return;} if(!left)return;
  for(let r=row;r;r&=r-1n)walk(m|(r&-r),left-1);
 }
 walk(0n,k);best[d]={num:sol.size,cores:cl.map(m=>U.filter(x=>m>>BigInt(x)&1n)),examples:[...sol].slice(0,8).map(m=>U.filter(x=>m>>BigInt(x)&1n))};
}
return best;
})());
```
