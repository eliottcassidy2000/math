# Seven Gilbreath panels: exact seven/nine adaptive noisy residue budgets

The [exact two-read fixed certificate](https://github.com/eliottcassidy2000/math/blob/e1d231545f257027b26fa946a2de90aaa1b35eec/research/erdos-gilbreath-seven-panels-exact-two-mod3-reads.md) identifies five minimal disagreement sets for the actual tape versus any wrong-apex band-compatible tape in the seven-panel mod-3-only model. I independently replayed 11,813,195 tape/start pairs via incremental difference diagonals; bad counts by endpoint were 79,0,0,0,0,144687,127771. The same five minimal supports result. In fact all five already arise with at most four separated runs of changed residues, so the full antichain is visible in a low-run model, although that by itself does not certify higher-run tapes.

**New sharp adaptive result**: distinguishing the actual transcript from any tape with a wrong apex costs exactly **7 distinct indexed residue reads with one wrong report**, and **9 with one wrong plus one flagged erasure**, with no supplied starting residues. Each attempted site is used at most once. This is a planted certificate, not a classifier of arbitrary good vs bad tapes. A good tape other than the actual transcript may be rejected. The fixed mixed-fault benchmark is 12.

## Upper bound: monotone completion of the five-support hypergraph

Encode each observed residue as 0 if it equals the actual residue, 1 otherwise (a report outside {1,2} can be treated as 1). The allzero target is actual. Every wrong tape contains at least one of the five support sets below. For an upper bound enlarge the alternative family to *all supersets* of these sets. Group the 19 physical sites by their five-bit membership profile, with bits 0,...,4 in this listed order:

```
S0 = 8839,8849,8861,8887,8893,8923
S1 = 1551707,1551731,1551853,1551859,1551871,1551883,1551887
S2 = 1551793,1551853,1551883,1551887
S3 = 1551733,1551853,1551859,1551871,1551883,1551887
S4 = 1551733,1551757,1551763,1551773,1551791,1551853
profile: 1 2 4 10 14 16 24 30
counts:  6 2 1  2  2  4  1  1
```

Maintain the number of observed ones z (lie cost of actual) and the number of observed zeros on each S_i (minimum lie cost of a superset alternative). Clip at two. With one lie, stop when z>=2 or all five costs >=2. The minimax recursion tries each nonempty profile, decrements its count, and asks that both answers and (if available) the erasure branch win at one smaller depth. Erasure changes neither cost. This is an exact decision tree for the enlarged model because the unconstrained bits outside S_i are free. The recursion below returns 7 and 9, giving a valid upper bound for the real band model.

## Lower bound: concrete worlds, not arbitrary superset completions

The five minimal tapes alone are not enough: on that reduced family the same search gives only 6 and 8. Recover the missing joint ambiguity by allowing *compatible harmless changes* in the disjoint panel regions.

Restrict actual changes to the 19 sites above. Keep every other position equal to its actual mod-3 residue (including all middle panels). Enumerate the 2^6 subsets on the small region (both panels ending 8933 and 8951) and 2^13 subsets on the late region (both panels ending 1552079 and 1552121). Reconstruct each gap from its two allowed values and its pair of residues, choosing the unique matching option, or reject if neither matches. Compute both apices. There are 12 valid small-region patterns (one wrong), and 73 valid late-region patterns (nine wrong). Their independent product contains 172 distinct wrong worlds, since 12*73-11*64=172. These are genuine compatible tapes in the finite shared-region model, not fabricated arbitrary supersets. Any query outside the 19 sites has the same truthful answer on all these worlds and the actual transcript, so it cannot help in the minimax lower bound even with faults: the adversary can always give that truthful answer and preserve its fault budget.

Maintain two bitsets A,B of wrong worlds compatible with zero or one lie. On answer b, let M be the worlds whose queried bit equals b. Then A'=A&M, B'=(B&M)|(A&~M). Erasure preserves both bitsets. Also track the actual-transcript lie cost z. The recursion yields false at depth 6 with no erasure, true at 7; false at depth 8 with one erasure, true at 9. Thus the lower-bound family matches the monotone upper bound. In particular the actual safe adaptive cost cannot be inferred from the minimal supports alone.

## Reproducible minimax

The following uses the five sets above as arrays S and the Q,bands,raw panels from the linked source (its sieve generates the fixture, not data given to the verifier). No exact gap is given to the strategy; actual residues are used only as the planted comparison transcript.

```js
const T=[1,2,4,10,14,16,24,30],C=[6,2,1,2,2,4,1,1];
function upper(e,k){
 const memo=new Map();
 function go(c,m,e,k){
  if(m[0]>1||m.slice(1).every(x=>x>1))return true;
  if(!k)return false;
  const key=c.join(',')+'|'+m.join('')+'|'+e+'|'+k;
  if(memo.has(key))return memo.get(key);
  for(let i=0;i<T.length;i++)if(c[i]){
   c[i]--;let ok=true;
   for(let b of [0,1]){
    const n=m.map((x,j)=>Math.min(2,x+(j===0?b:(!b&&!!(T[i]&(1<<(j-1)))?1:0))));
    if(!go(c,n,e,k-1)){ok=false;break;}
   }
   if(ok&&e&&!go(c,m,e-1,k-1))ok=false;
   c[i]++;if(ok){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return go(C.slice(),Array(6).fill(0),e,k);
}
const names=[...new Set(S.flat())].sort((a,b)=>a-b);
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]};
function worlds(ids,n){
 let list=[];
 for(let m=0;m<(1<<n.length);m++){
  const ch=new Set(n.filter((q,i)=>m>>i&1));let ok=true,bad=false;
  for(let j of ids){
   const {Q,bands,raw}=panels[j];
   let r=Q.map(q=>ch.has(q)?3-q%3:q%3),a=[];
   for(let i=0;i<bands.length;i++){
    let x=[bands[i],bands[i]+2].find(x=>(r[i]+2*x)%3===r[i+1]);
    if(x===undefined){ok=false;break;}a.push(x);
   }
   if(!ok)break;if(apex(a)!==apex(raw))bad=true;
  }
  if(ok)list.push([m,bad]);
 }
 return list;
}
const W0=worlds([0,1],names.slice(0,6)),W1=worlds([5,6],names.slice(6));
let bad=[];
for(const [a,ab] of W0)for(const [b,bb] of W1)if(ab||bb)bad.push(a|(b<<6));
if(W0.length!==12||W1.length!==73||bad.length!==172)throw Error("bad worlds");
const N=19,U=(1n<<BigInt(bad.length))-1n,B=Array(N).fill(0n);
for(let i=0;i<bad.length;i++)for(let j=0;j<N;j++)if(bad[i]>>j&1)B[j]|=1n<<BigInt(i);
function lower(e,k){
 const memo=new Map();
 function go(left,a,b,z,e,k){
  if(z>1||!(a|b))return true;if(!k)return false;
  let key=[left,a,b,z,e,k].join('|');if(memo.has(key))return memo.get(key);
  for(let j=0;j<N;j++)if(left>>j&1){
   const n=left^(1<<j),one=B[j],zero=U^one;
   if(!go(n,a&zero,(b&zero)|(a&one),z,e,k-1))continue;
   if(!go(n,a&one,(b&one)|(a&zero),z+1,e,k-1))continue;
   if(e&&!go(n,a,b,z,e-1,k-1))continue;
   memo.set(key,true);return true;
  }
  memo.set(key,false);return false;
 }
 return go((1<<N)-1,U,0n,0,e,k);
}
if(!upper(0,7)||!upper(1,9)||lower(0,6)||lower(1,8))throw Error("fault budget");
```

## Structure dictionary

* [Collatz 30-wrap six/eight split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-thirty-wrap-six-vs-eight-feedback-sharp.md): the exact adaptive cost depends on the chosen property, not full order recovery.
* [Brier erasure mask feedback](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier-erasure-mask-feedback-packing.md): distinct cells and disjoint support patterns change feedback cost versus repeated reads.
* [Fixed pair cliques versus fault-state feedback](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pair-cliques-versus-fault-state-feedback.md): the clean and spent candidates must be carried jointly; here harmless additional changes are exactly what force the extra adaptive step.

This is a finite adaptive observer theorem for the mod-3-only model. It neither replaces the zero-read mod-15 wheel nor proves prime adjacency or the universal Gilbreath conjecture.
