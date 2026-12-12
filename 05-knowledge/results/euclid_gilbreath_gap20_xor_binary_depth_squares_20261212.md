# A two-site XOR at the gap-20 binary-entry threshold

Inside the marked gap-20 residue model there are inclusion squares with binary-entry depths
```
neither site: 13     exactly one site: 29     both sites: 13 .
```
All four vertices retain **all six original bases**. Thus adding a single admissible site can either delay or accelerate binary entry by sixteen rows, even within one square. The conclusion is about these half-gap words, not actual prime-window dynamics.

## An explicit square

In the [208-site envelope](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) omit the fixed nine half-offsets
```
8,18,140,288,402,414,422,567,617
```
and take either, neither, or both of half-offsets 393 and 395. The resulting set sizes are 197, 198, 198, and 199. With neither or both present the first binary row is 13. With exactly one present the first binary row is 29 and there is just one 2 at depth 28, in each case supported on the same endpoints 362 and 479. Thus the issue is not a mere shift in where the last defect is counted.

## Exact census in this slice

There are exactly 18 such inclusion squares in the given orientation if we require all six bases, endpoint depths exactly 13, and both middle depths exactly 29. **Every one toggles the same pair {393,395}.** They account for 36 different middle sets (their companion is unique under this pair), out of [Ramanujan's 42 size-198 depth-29 sets](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13). This count is for a square, not a claim that these are the only possible nonmonotone edits.

For completeness first enumerate all admissible size-198 sets with at least one base. For each base, select one empty residue class per active prime. A completion's omitted sites contain at least one such union, which can be replaced by a minimal union; pad each minimal union to size ten by omissions outside the base. Deduplicate across all six bases. This independently gives 100,418 sets and 42 late sets. For each late set, add a skipped site producing a valid depth-13 top, then remove a retained non-base site. Test that the exchanged 198-set is also late and the resulting 197-set enters at 13. The ordering on the two sites counts each square once. The replay enforces the preservation of the union of the bases at the middle and bottom. Binary entry is measured on the entire row, not only on the residual interval.

## Replay

Adapted from Hardy's linked base-and-envelope enumeration.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const pools=[new Set(),new Set(),new Set(),new Set()],sizes=[];
const dens=new Set(),seeds=[];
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
  const cb=C.map(x=>1n<<BigInt(x));
  for(const m of M){
   const n=pop(m);if(n>10)continue;
   const L=cb.filter(b=>!(b&m));
   function rec(j,t,v){if(!t){dens.add(v);return;}for(let i=j;i+t<=L.length;i++)rec(i+1,t-1,v|L[i]);}
   rec(0,10-n,m);
  }
}


const Bmask=U.map(x=>1n<<BigInt(x));
function scan(Ds){
 const count={},W=new Uint16Array(208),a=new Uint8Array(208),long=[],holes=new Uint16Array(208);
 let max=0;
 for(const M of Ds){
  let len=0,h=0;
  for(let j=0;j<208;j++)if(!(M&Bmask[j]))W[len++]=U[j];else holes[h++]=U[j];
  let d=0,v=0,l=len-1;
  for(let j=0;j<l;j++){const g=W[j+1]-W[j];a[j]=g;v|=g;}
  let pre=[];
  while(v>1){
   if(d>=max-1)pre=Array.from(a.slice(0,l));
   v=0;
   for(let j=0;j<l-1;j++){const g=Math.abs(a[j]-a[j+1]);a[j]=g;v|=g;}
   l--;d++;
  }
  count[d]=(count[d]||0)+1;
  if(d>max){max=d;long.length=0;}
  if(d===max)long.push([Array.from(holes.slice(0,h)),pre.flatMap((v,i)=>v>1?[[v,W[i],W[i+d-1]]]:[])]);
 }
 return {n:Ds.size,max,count,long};
}

const result=scan(dens),pG=Q.filter(p=>p>2&&p<=199);
const last=new Set(result.long.map(([M])=>M.reduce((s,x)=>s|(1n<<BigInt(x)),0n)));
function depth(S){const a=S.slice(1).map((x,i)=>x-S[i]);let d=0,l=a.length;while(a.slice(0,l).some(v=>v>1)){for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);d++;l--;}return d;}
const fixed=new Set(B.flat()),sq=[];
for(const [M] of result.long){
 const mask=M.reduce((s,x)=>s|(1n<<BigInt(x)),0n);
 const S=U.filter(x=>!(mask&(1n<<BigInt(x))));
 if([...fixed].some(x=>!S.includes(x)))continue;
 for(const x of M){
  const T=[...S,x].sort((a,b)=>a-b);
  if(!pG.every(p=>holes(T,p).length)||depth(T)!==13)continue;
  for(const y of S){
   if(fixed.has(y)||y<x)continue;
   const next=mask^(1n<<BigInt(x))^(1n<<BigInt(y));
   if(!last.has(next))continue;
   if(depth(S.filter(z=>z!==y))===13)sq.push([x,y,M]);
  }
 }
}
console.log({n:sq.length,sites:sq.map(a=>a.slice(0,2)),first:sq[0]});

```
