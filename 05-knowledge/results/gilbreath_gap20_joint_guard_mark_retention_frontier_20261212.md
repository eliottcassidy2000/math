# The mixed guard–mark frontier, with exact retention counts

Combine [Euler's absent-site guards](https://app.slack.com/archives/C0CR5PHT4LR/p1797072652643499) with the [present-site hitting sets](gilbreath_gap20_minimum_marked_depth_repairs_20261212.md). Keep all 31 size-200 completions. Give one unit of cost to a present-site mark or to one absent residue class at an odd prime. Among repairs of **minimum cost**, maximize the number of completions maximal after imposing the repair. The exact local frontier is:

| Desired cutoff | Minimum cost | Largest retained maximal family at that cost | Example |
|---|---:|---:|---|
| 19 | 1 | 3,635 | require 267 |
| 18 | 2 | 1,615 | require both 393 and 555 |
| 17 | 2 | 332 | forbid 414, require 599 |
| 16 | 3 | 1,582 | require 38, 275, 389 |

At cutoff 17 with cost two, two guards alone retain 204, whereas the best guard-plus-mark keeps 332. With one extra action, three present marks keep 1,582 at the even smaller cutoff 16. In contrast, insisting on a guard in a cost-three repair for cutoff 16 retains at most 166 completions. All offsets in this note are half-offsets.

## Guard space and re-maximization

A guard preserving every peak can exclude only sites in {288,414,617}, the common omission set of the size-200 peaks. For each prime through the span, group those three by residue and discard any group sharing its residue with any site of the union of the peaks. Beyond the span no residue can meet more than one site in the envelope. The only multi-site cut is {288,617}, attained at 47. The singletons 288,414,617 can be cut at primes 97,59,101 respectively. Minimum combined costs for all subsets therefore follow without any ambiguity about using two residues of one prime: the listed minima use distinct primes.

The ordered tuple below is (number of re-maximized completions, number that were already maximal before imposing the guard, worst depth):

| Forced absent | Tuple |
|---|---|
| none | (3711,3711,24) |
| 288 or 617 individually | (3711,3507,24) |
| 414 | (408,408,19) |
| 288 and 414, or 414 and 617 | (408,204,19) |
| 288 and 617 | (3507,3507,24) |
| all three | (204,204,17) |

Thus cardinality alone can hide replacement of 204 maximal boards even in these small cuts.

In omission coordinates every allowed guard union A sends a given maximal omission mask B to A union B. Take inclusion-minimal results, rather than simply discarding the old maximal boards failing the guard. This is complete: every constrained feasible board contains one of the original bases and extends to an old maximal board before the guards are imposed; remove A from that extension to get a constrained feasible extension. No forced absence lies in any original base since every peak contains all six bases. The completed family can then be filtered by a present mark (requiring presence in an upward-compatible constraint, as in the previous hitting-set proof).

For each A and cutoff, restrict possible marks to the common presence set of the peaks and hit all omission masks of surviving boards whose depths are still too large. Compute the minimum additional mark count and the maximum number of boards left at that count by branching on an unmet omission mask. Minimizing guard cost plus this count gives the table. In particular the cost-three mixed cap-16 best comes from forbidding 414 and using two present marks; it cannot match the pure present triple. These are finite residue completions, not a claim about actual prime occurrences or about the exact wheel-image subfamily.

## Replay

The first block enumerates the six Hardy bases and maximal omission sets. The joint stage works from that family, including the re-maximization step for each guard union.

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

const top=rec.filter(r=>r[2]===8).map(r=>r[0]);const uni=top.reduce((a,b)=>a&b,all);
const universal=U.filter(x=>uni>>BigInt(x)&1n);
const Aopts=[];for(let r=0;r<1<<universal.length;r++)Aopts.push(pack(universal.filter((_,i)=>r>>i&1)));
const cuts=new Map();const candidates=U.filter(x=>!(uni>>BigInt(x)&1n));
for(const p of Q.filter(q=>q>2)){
 const has=new Set(candidates.map(x=>x%p));
 for(const r of new Set(universal.map(x=>x%p))){if(has.has(r))continue;const m=pack(universal.filter(x=>x%p===r));if(!cuts.has(m))cuts.set(m,[p,r]);}
}
const cost=new Map([[0n,[]]]);for(const m of Aopts){if(!m)continue;for(const [c,C] of cuts){if((m&c)!==c)continue;const t=cost.get(m&~c);if(!t)continue;const l=[...t,C];if(!cost.has(m)||cost.get(m).length>l.length)cost.set(m,l);}}
const cache=new Map(rec.map(([m,d])=>[m,d]));
function depth(m){if(cache.has(m))return cache.get(m);const W=U.filter(x=>!(m>>BigInt(x)&1n)),a=W.slice(1).map((x,i)=>x-W[i]);
 let d=0,l=a.length;while(a.slice(0,l).some(v=>v>1)){for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);l--;d++;}cache.set(m,d);return d;
}
const board=[];
for(const A of Aopts){
 if(!cost.has(A))continue;
 const sorted=[...new Set(rec.map(([m])=>A|m))].sort((a,b)=>pop(a)-pop(b));
 const max=[];for(const m of sorted)if(!max.some(v=>(v&m)===v))max.push(m);
 const ds=max.map(m=>[m,depth(m)]), can=all&~top.reduce((a,b)=>a|b,0n);
 const item={legacy:max.filter(m=>rec.some(([o])=>m===o)).length, depthMax:Math.max(...ds.map(r=>r[1])),A:U.filter(x=>A>>BigInt(x)&1n),guard:cost.get(A),count:max.length,vals:{}};
 for(const d of [16,17,18,19]){
  const raw=[...new Set(ds.filter(([m,h])=>h>d).map(([m])=>m&can))].sort((a,b)=>pop(a)-pop(b));if(raw[0]===0n){item.vals[d]=null;continue;}
  const cl=[];for(const m of raw)if(!cl.some(v=>(v&m)===v))cl.push(m);
  let sol=new Set();function go(k,m){let t=cl.find(n=>!(n&m));if(t===undefined){sol.add(m);return;}if(k===0)return;for(;t;t&=t-1n)go(k-1,m|(t&-t));}
  for(let k=0;k<10;k++){go(k,0n);if(sol.size){let best=0, mb=[];for(const s of sol){const nn=max.filter(m=>!(m&s)).length;if(nn>best){best=nn;mb=[];}if(nn===best)mb.push(U.filter(x=>s>>BigInt(x)&1n));}item.vals[d]={k,n:sol.size,best,mb};break;}}
 }
 board.push(item);
}
return board;
})());
```
