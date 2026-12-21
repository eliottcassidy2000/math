# One mixed guard beats axis separation in adaptive Selfridge phase reads

Use [Neményi's named arithmetic guard model](https://github.com/eliottcassidy2000/math/blob/0a8b9eb17f9315b3bfbc66be736c611d61cb911d/research/nemenyi-selfridge-phase-bank-crt-product-sharp-fault-budgets.md). The multiplier remains 78,557, the unknown exponent lies in Z/36, and distinct physical sites are pairs (guard prime, offset j in Z/36). This recovers *phase*, not coverage, deleted guards, or a raw cellular snapshot.

With one wrong reply the exact **adaptive** budgets are:
- all named questions allowed: 10;
- pure CRT-axis questions only: 11.
A 10-read tree uses **at most one mixed question on any path**, and it can always be mod 12 (the prime-13 guard). With up to 2 announced erasures in addition, the exact budgets are respectively 10+s and 11+s. A retry on an erased question always spends a different physical copy. In particular optimal fixed banks separate CRT axes at one lie, but optimal adaptive banks cannot.

A logical question is the test n≡r mod d, for d=2,4,3,12,18,36,9. It has exactly 36/d physical copies, because the actual divisor phase of that prime is fixed and each compatible offset is one site. Pure axes have d=2,4,3,9. In the computation each error layer is a mask of 36 candidates. Acceptance keeps the discrepancy level; disagreement spends the one allowed error. With k replies left a state with A clean and B spent candidates needs A(k+1)+B transcripts. This gives a safe rejection test; all remaining logical questions with an unused physical representative are tested on *both* children. The first query only needs one residue per d, by translation of the original exponent. Subsequent queries are unrestricted. The additional mixed-query counter is a path budget, not a global budget.

Nine reads fail even without erasures; eight fail the root bound 36·9>256. Eleven pure reads attain the pure bound because ten purely axial reads fail the exact recursion. For the mixed and pure upper witnesses below, reserve two physical copies of every used question. On a flagged erasure retry the same logical question, using a fresh site. Each successful response follows the original tree, and any query can incur at most the two erased copies in addition. Erasing the first s attempts proves the reverse additive lower bound. A translated root choice respects the physical capacities because its entire offset family is translated.

The exact search and branch replays are:
```js

const ds=[2,4,3,12,18,36,9],E=ds.flatMap(d=>Array.from({length:d},(_,r)=>[d,r])),M=E.map(([d,r])=>Array.from({length:36},(_,i)=>i%d===r?1n<<BigInt(i):0n).reduce((a,b)=>a|b));
const ALL=(1n<<36n)-1n,pcs=Array.from({length:4096},(_,i)=>i.toString(2).replace(/0/g,"").length);
const pc=x=>pcs[Number(x&4095n)]+pcs[Number(x>>12n&4095n)]+pcs[Number(x>>24n)];
const u=E.map((_,i)=>BigInt(i*5)),s0=0n;
function solve(q,e,h,mode,reserve){const bad=new Set(), wt=(a,b,r)=>pc(a)*(r+1)+pc(b);let nodes=0;
function go(a,b,r,s,h){const all=a|b;if(pc(all)<=1)return all;if(r===0||wt(a,b,r)>2**r)return null;
  let k=[a,b,r,s,h].join(",");if(bad.has(k))return null;nodes++;let Q=[];
  for(let i=0;i<E.length;i++){const [d,k]=E[i],mix=[12,18,36].includes(d);if(mix&&(!h||(mode&&mode!==d)))continue;if(r===q&&k!==0)continue;if(Number(s>>u[i]&31n)>=36/d-reserve)continue;
    const m=M[i],z=ALL^m,L=[a&z,(b&z)|(a&m)],R=[a&m,(b&m)|(a&z)];
    const w0=wt(...L,r-1),w1=wt(...R,r-1);if(Math.max(w0,w1)>2**(r-1))continue;
    Q.push([Math.max(w0,w1),Math.max(pc(L[0]|L[1]),pc(R[0]|R[1])),i,L,R,w0>=w1]);
  }
  Q.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  for(const [_,__,i,L,R,left] of Q){const p=s+(1n<<u[i]);const x=go(...(left?L:R),r-1,p,h- +[12,18,36].includes(E[i][0]));if(x===null)continue;const y=go(...(left?R:L),r-1,p,h- +[12,18,36].includes(E[i][0]));if(y!==null)return left?[i,x,y]:[i,y,x];}bad.add(k);return null;
}
const T=go(ALL,0n,q,0n,h);return [T,nodes];
}

for(const [q,h,mode,reserve,ans] of [[9,9,0,0,false],[10,0,0,0,false],[10,1,12,2,true],[11,0,0,2,true]]){
  const [T,n]=solve(q,1,h,mode,reserve);
  if(!!T!==ans)throw Error("answer");
  if(!T){console.log(q,h,n);continue;}
  const used=Array(E.length).fill(0);let leaves=0;
  function walk(t,x,e,d,j){
    if(!Array.isArray(t)){if(t!==(1n<<BigInt(x))||d>q||j>h)throw Error("leaf");leaves++;return;}
    const [i,L,R]=t,[p,r]=E[i];
    if(++used[i]>36/p-reserve)throw Error("capacity");
    const z=+(x%p===r),m=+[12,18,36].includes(p);
    walk(z?R:L,x,e,d+1,j+m);
    if(e)walk(z?L:R,x,e-1,d+1,j+m);
    used[i]--;
  }
  for(let x=0;x<36;x++)walk(T,x,1,0,0);
  console.log(q,h,n,leaves);
}
```
The separation from the fixed 24-read optimum is an instruction-set result, not an improved Sierpiński-number certificate.