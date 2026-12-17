# Sharp endpoint 512 for a mixed lie-and-erasure audit of the 69 survivors

Extend [Hardy's one-lie and two-erasure audit](https://github.com/eliottcassidy2000/math/blob/7e7be9f13cfe18cd0f9b8da0b1dff7dc34de366d/research/gilbreath-69-adaptive-seven-lie-two-erasure.md) to **one adversarial wrong Boolean plus one flagged erasure**, with no physical rereads. The audit distinguishes the all-zero hypothesis from the 69 specified marked survivor rows. Eligibility at an address is still per record: an unwatched site falsely identified as composite cannot be used as evidence.

**The earliest possible physical endpoint is 512 at any depth.** At 512, ten adaptive queries suffice. Eight queries do not suffice even through offset 540, and the lower certificate below also excludes nine at endpoint 512. Thus ten is sharp at the earliest endpoint. The lower bound of eight at unrestricted endpoint follows from erasing the first query and then applying the seven-query one-lie lower bound. None of these is a prime-window realization or a statement about Gilbreath's first fold.

### Why the endpoint is exact

One row has only three genuine positive addresses below 512, and four by 512. The fourth-positive depth of this row is a necessary physical bound: an adversary can erase one of the three positives and flip another to zero, leaving at most one positive. The same transcript is possible under the all-zero hypothesis (the remaining positive is its one lie; the erasure is allowed). This covers fully adaptive query orders. It is sharp because the displayed tree finishes by 512 under all placements of both faults.

### Mixed-state recurrence

Store z and o, the rows at mismatch count zero and one among nonerased reports; unused address set W; remaining reads l and erasures e; and positive count h on the live all-zero branch. As soon as h=2 reject, so h is 0 or 1 in live states. There are three possible branches at mask v:

- zero: `(z\v,(o\v)∪(z∩v))`;
- one: `(z∩v,(o∩v)∪(z\v))` and raise h;
- erasure: leave z,o,h unchanged and consume one erasure.

All branches consume the address. A row in z needs at least 3−h+e future positive sites available; a row in o needs at least 2−h+e. Otherwise the future adversary can hide enough true positives to remain compatible with the ideal row. A second necessary bound is an ordinary unordered multicover with demands two for z and one for o, budget l−e: after immediately erasing all remaining e reports, the all-zero path must remove every row. This bound is used only as a pruning step. When h=1 and no erasure remains, only the all-zero continuation is nonterminal. Thus the exact next-address search can branch on the available hits of one unmet row without losing strategies, just as in the ordinary cover. Else every useful first read is tried.

### Replay

Supply A from the [69-row source](https://github.com/eliottcassidy2000/math/blob/43d8f1f24ca8b7565401fca48fba008cb27f0405/research/gilbreath-five-three-free-tail-cores-through-1e16.md). For that source's terminal audit, the composite bit is the existing base-two modular failure bit on marked wanted sites. No probabilistic primality decisions are used by this replay.

```js

function solve(A,H,b,e=1){
 const V=[...new Set(A.flat())].filter(x=>x<=H).sort((a,b)=>a-b),n=V.length;
 const full=(1n<<BigInt(A.length))-1n;
 const B=V.map((_,i)=>1n<<BigInt(i)), F=A.map((_,i)=>1n<<BigInt(i)), M=V.map(d=>A.reduce((s,r,i)=>r.includes(d)?s|F[i]:s,0n));
 const row=F.map(t=>M.reduce((s,m,i)=>m&t?s|B[i]:s,0n)), dead=new Set, mini=new Map;
 const bc=u=>{let n=0;while(u){u&=u-1n;n++;}return n;};
 function cov(a,b,W,l){
  if(!(a|b))return true; if(l<1)return false;
  const key=[a,b,W,l].join(",");if(mini.has(key))return mini.get(key);
  let pivot=null,best=Infinity;
  for(let i=0;i<F.length;i++)if((a|b)&F[i]){
    const C=W&row[i],d=1+Number(!!(b&F[i])),q=bc(C);
    if(Math.min(q,l)<d){mini.set(key,false);return false;}
    if(q-d<best){best=q-d;pivot=C;}
  }
  let I=V.map((_,i)=>i).filter(i=>pivot&B[i]);
  for(const i of I){const m=M[i];if(cov((a&~m)|(b&m),b&~m,W^B[i],l-1)){mini.set(key,true);return true;}}
  mini.set(key,false);return false;
 }
 function go(z,o,W,l,e,h){
  if(!(z|o))return 1;if(l<1)return null;
  const k=[z,o,W,l,e,h].join(",");if(dead.has(k))return null;
  let pivot=null,best=Infinity;
  for(let i=0;i<A.length;i++)if((z|o)&F[i]){
   const q=bc(W&row[i]),d=2-h+e+Number(!!(z&F[i]));
   if(Math.min(q,l)<d){dead.add(k);return null;}
   if(q-d<best){best=q-d;pivot=row[i];}
  }
  if(!cov(o,z,W,l-e)){dead.add(k);return null;}
  const I=V.map((_,i)=>i).filter(i=>(W&B[i])&&(M[i]&(z|o))&&(!(h&&!e)||(B[i]&pivot)));
  I.sort((i,j)=>bc(M[j]&(z|o))-bc(M[i]&(z|o)));
  for(const i of I){let m=M[i],w=W^B[i];
   const f=e?go(z,o,w,l-1,e-1,h):1;if(!f)continue;
   const a=go(z&~m,(o&~m)|(z&m),w,l-1,e,h);if(!a)continue;
   const p=h?1:go(z&m,(o&m)|(z&~m),w,l-1,e,1);if(!p)continue;
   return [V[i],a,p,f];
  }
  dead.add(k);return null;
 }
 const tree=go(full,0n,(1n<<BigInt(n))-1n,b,e,0);
 return {tree,states:dead.size};
}

function replay(tree,A){let max=0;for(const row of [[],...A]){const R=new Set(row);function go(t,seen,lie,era,pos,b){if(t===1){if(R.size)throw Error("false accept");max=Math.max(max,b);return;}const [d,z,o,e]=t;if(d>512||seen.includes(d))throw Error("bad query");const k=+R.has(d);for(const [v,l,r] of [[k,lie,era],...(!lie?[[1-k,1,era]]:[]),...(!era?[[2,lie,1]]:[])]){if(v===1&&pos){if(!R.size)throw Error("false reject");max=Math.max(max,b+1);continue;}go(v===0?z:v===1?o:e,[...seen,d],l,r,pos+(v===1),b+1);}}go(tree,[],0,0,0,0);}return max;}
const T=[6,[14,[2,[0,[212,[510,1,[152,[66,1,1,[74,1,1,1]],1,[156,[66,1,1,1],1,1]],[152,[66,1,[74,1,1,1],1],[156,1,1,1],1]],[30,[216,[66,1,1,[74,1,1,1]],1,[510,[66,1,1,1],1,1]],1,[216,[510,[62,1,1,1],1,1],1,1]],[30,[216,[66,1,[74,1,1,1],1],[510,[66,1,1,1],1,1],1],[180,[74,1,1,1],1,1],1]],[212,[30,[164,1,1,[216,1,1,1]],1,[66,[180,[510,1,1,1],1,1],1,1]],1,[30,[180,[66,[164,1,1,1],1,1],1,1],1,1]],[212,[30,[216,1,[510,1,1,1],1],[66,[180,[62,1,1,1],1,1],1,1],1],[180,[30,[66,[74,1,1,1],1,1],1,1],1,1],1]],[510,[180,[66,[0,1,1,[152,1,1,1]],1,[74,[0,1,1,1],1,1]],1,[212,[164,[66,1,1,1],1,1],1,1]],1,[212,[180,[156,[66,1,1,1],1,1],1,1],1,1]],[0,[212,[510,[66,[152,1,[156,1,1,1],1],[74,1,1,1],1],[216,[152,[30,1,1,1],1,1],1,1],1],[180,[216,[74,1,1,1],1,1],1,1],1],[30,[180,[212,[164,1,1,1],1,1],1,1],1,1],1]],[212,[2,[0,[216,[30,1,1,[66,[62,1,1,1],1,1]],1,[30,[164,[74,1,1,1],1,1],1,1]],1,[30,[66,[164,[74,1,1,1],1,1],1,1],1,1]],1,[0,[30,[216,[510,[50,1,1,1],1,1],1,1],1,1],1,1]],1,[512,[0,[30,[66,[216,[2,1,1,1],1,1],1,1],1,1],1,1],1,1]],[2,[212,[0,[216,[30,1,[66,[510,1,1,1],1,1],1],[164,[74,1,1,1],1,1],1],[30,[66,[510,1,1,1],1,1],1,1],1],[512,[0,[74,[30,[66,1,1,1],1,1],1,1],1,1],1,1],1],[212,[0,[510,[156,[66,1,1,1],1,1],1,1],1,1],1,1],1]],[14,[2,[0,[216,[66,[212,[30,1,1,[62,1,1,1]],1,[512,[30,[62,1,1,1],1,1],1,1]],1,[212,[74,[30,1,1,1],1,1],1,1]],1,[212,[164,[74,[30,1,1,1],1,1],1,1],1,1]],1,[212,[180,[510,[512,[66,[30,1,1,1],1,1],1,1],1,1],1,1],1,1]],1,[212,[0,[180,[66,[74,[164,[30,1,1,1],1,1],1,1],1,1],1,1],1,1],1,1]],1,[212,[512,[0,[216,[480,[180,[66,[2,1,1,1],1,1],1,1],1,1],1,1],1,1],1,1],1,1]],[14,[2,[0,[216,[30,[74,[212,1,[512,1,1,1],1],[494,1,1,1],1],[212,[510,[62,[50,1,1,1],1,1],1,1],1,1],1],[164,[74,[212,1,1,1],1,1],1,1],1],[30,[180,[216,[512,[66,1,1,1],1,1],1,1],1,1],1,1],1],[510,[0,[66,[74,[180,[152,1,1,1],1,1],1,1],1,1],1,1],1,1],1],[212,[512,[0,[30,[216,[510,[2,[50,1,1,1],1,1],1,1],1,1],1,1],1,1],1,1],1,1],1]];
if(Math.max(...A.map(r=>r[3]))!==512||replay(T,A)!==10)throw Error("endpoint");
if(solve(A,540,8,1).tree)throw Error("mixed lower bound");
```

Design comparisons: the [Sudoku no-reread model](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) treats unused addresses separately from surviving rows; the [Schläfli matching-cap reserve](https://github.com/eliottcassidy2000/math/commit/b22348a81224148955dcaf12e535776fbb1dbbd2) makes a row-specific capacity a useful pruning certificate; the [fixed-stem wheel obstructions](https://github.com/eliottcassidy2000/math/commit/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e) preserve a marked physical address while varying its possible witnesses.

## Nine reads at 512 are impossible: a 28-row lower certificate

A constraint-generation pass starts with the tight four-hit rows, proposes a nine-read tree for those constraints, and feeds back an actual survivor the proposed tree mishandles. It ends with the following 28 zero-based rows of A:
     
    47, 11, 46, 50, 54, 58, 59, 60, 4, 6, 20, 29, 34, 37, 39, 40, 43, 48, 52, 53, 65, 8, 35, 51, 57, 1, 61, 12.

The mixed recurrence is infeasible even on that subset (2,982,499 failed main states in the replay). Thus **ten queries is sharp at physical endpoint 512**. This does not determine the first endpoint at which nine queries suffice. Addresses that hit no surviving row in a state can be skipped: fixing their truthful zero answer retains a feasible continuation with no more faults or reads. This permits the trimmed state key below. In the unordered cover used only as a feasibility bound, a dominating available column can be tried before a dominated one that hits the same pivot. If the solution uses both, put the dominating column first; otherwise replace the dominated one. Neither shortcut drops ordered alternatives on the mixed live spine.

```js

function solveTrim(A,H,b,e=1){
 const V=[...new Set(A.flat())].filter(x=>x<=H).sort((a,b)=>a-b),n=V.length;
 const full=(1n<<BigInt(A.length))-1n;
 const B=V.map((_,i)=>1n<<BigInt(i)), F=A.map((_,i)=>1n<<BigInt(i)), M=V.map(d=>A.reduce((s,r,i)=>r.includes(d)?s|F[i]:s,0n));
 const row=F.map(t=>M.reduce((s,m,i)=>m&t?s|B[i]:s,0n)), dead=new Set, mini=new Map;
 const bc=u=>{let n=0;while(u){u&=u-1n;n++;}return n;};
 function cov(a,b,W,l){
  if(!(a|b))return true; if(l<1)return false;
  let used=0n;for(let i=0;i<F.length;i++)if((a|b)&F[i])used|=row[i];
  W&=used; l=Math.min(l,bc(W)); 
  const key=[a,b,W,l].join(",");if(mini.has(key))return mini.get(key);
  let pivot=null,best=Infinity;
  for(let i=0;i<F.length;i++)if((a|b)&F[i]){
    const C=W&row[i],d=1+Number(!!(b&F[i])),q=bc(C);
    if(Math.min(q,l)<d){mini.set(key,false);return false;}
    if(q-d<best){best=q-d;pivot=C;}
  }
  let I=V.map((_,i)=>i).filter(i=>pivot&B[i]);
  for(const i of I){const m=M[i];if(cov((a&~m)|(b&m),b&~m,W^B[i],l-1)){mini.set(key,true);return true;}}
  mini.set(key,false);return false;
 }
 function go(z,o,W,l,e,h){
  if(!(z|o))return 1;if(l<1)return null;
  let used=0n;for(let i=0;i<F.length;i++)if((z|o)&F[i])used|=row[i];
  W&=used;l=Math.min(l,bc(W));
  const k=[z,o,W,l,e,h].join(",");if(dead.has(k))return null;
  let pivot=null,best=Infinity;
  for(let i=0;i<A.length;i++)if((z|o)&F[i]){
   const q=bc(W&row[i]),d=2-h+e+Number(!!(z&F[i]));
   if(Math.min(q,l)<d){dead.add(k);return null;}
   if(q-d<best){best=q-d;pivot=row[i];}
  }
  if(!cov(o,z,W,l-e)){dead.add(k);return null;}
  const I=V.map((_,i)=>i).filter(i=>(W&B[i])&&(M[i]&(z|o))&&(!(h&&!e)||(B[i]&pivot)));
  I.sort((i,j)=>bc(M[j]&(z|o))-bc(M[i]&(z|o)));
  for(const i of I){let m=M[i],w=W^B[i];
   const f=e?go(z,o,w,l-1,e-1,h):1;if(!f)continue;
   const a=go(z&~m,(o&~m)|(z&m),w,l-1,e,h);if(!a)continue;
   const p=h?1:go(z&m,(o&m)|(z&~m),w,l-1,e,1);if(!p)continue;
   return [V[i],a,p,f];
  }
  dead.add(k);return null;
 }
 const tree=go(full,0n,(1n<<BigInt(n))-1n,b,e,0);
 return {tree,states:dead.size};
}

const hard=[47,11,46,50,54,58,59,60,4,6,20,29,34,37,39,40,43,48,52,53,65,8,35,51,57,1,61,12];
const lower=solveTrim(hard.map(i=>A[i]),512,9,1);
if(lower.tree!==null||lower.states!==2982499)throw Error("nine-read obstruction");
```
