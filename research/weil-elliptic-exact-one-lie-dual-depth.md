# Exact one-error read budgets for all four labeled elliptic boards

The four adaptive worst-case budgets, in order G, C31, C5, trivial, are **26, 74, 97, 299**. This closes the two one-read gaps in [Neményi's product bounds](https://github.com/eliottcassidy2000/math/blob/0b2505235ae1c62747930970b1f2d6cabd6d320b/research/nemenyi-elliptic-one-lie-clean-depth-product-budgets.md). The physical reread convention is the same as there: allow rereads on the two singleton arcs of the unrestricted board; no other physical arc needs a reread. No reversal quotient.

## The simultaneous sector strategy

One and the same tree for the 60 words stops by depth **11 on every truthful transcript**, still certifying against one lie, and by depth **12 on every legal transcript**. Separate clean and worst-case optima do not by themselves imply this compatibility.

Maintain the disjoint sets A and B of words with zero and one disagreement. Stop when their union has size at most one. A represents exactly the transcripts on which the global lie has not yet been spent in this sector; after a successful decode the sector can therefore announce whether a lie has occurred. Track a pair of remaining budgets, worst case d and clean c. Every answer reduces d by one; it reduces c by one only if its new A is nonempty, otherwise the clean condition vanishes. The standard necessary sphere capacity (d+1)|A|+|B| <= 2^d is safe for the worst-case branch even though it would not be safe using c. For the clean branch use only |A| <= 2^c. Both bounds count transcripts, not future distinct words. The following search checks simultaneous feasibility, with the first query fixed by rotation. It also generates a tree by retaining the first successful query at each state. The signed cube chart transports it, including its clean/spent flag, to the corner.

```js
const W = [];
for (let s=0;s<20;s++) for (const l of [9,10,11]) {
  let x=0; for(let j=0;j<l;j++) x|=1<<((s+j)%20); W.push(x);
}
const full=(1n<<60n)-1n;
const S=Array.from({length:20},(_,i)=>W.reduce((m,w,k)=>
  m|((w>>i)&1?1n<<BigInt(k):0n),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}

const memo=new Map();
let calls=0;
function wins(a,b,d,c,root=false){
 const n=pc(a),j=pc(b);
 if(n+j<=1)return true;
 if((n&&!c)||!d||(d+1)*n+j>2**d||(n&&n>2**c))return false;
 const key=a|(b<<60n)|(BigInt(16*d+c)<<120n);
 if(memo.has(key))return memo.get(key);
 calls++;
 const qs=[];
 for(let i=0;i<(root?1:20);i++){
  const a1=a&S[i],a0=a^a1,b1=(b&S[i])|a0,b0=(b&~S[i])|a1;
  const z0=d*pc(a0)+pc(b0),z1=d*pc(a1)+pc(b1);
  if(Math.max(z0,z1)<=2**(d-1) && (!n||Math.max(pc(a0),pc(a1))<=2**(c-1)))
   qs.push([Math.max(z0,z1),z0>=z1,a0,b0,a1,b1]);
 }
 qs.sort((x,y)=>x[0]-y[0]);
 let good=false;
 for(const [,sw,a0,b0,a1,b1] of qs){
  const c0=a0?c-1:0,c1=a1?c-1:0;
  if(sw?wins(a0,b0,d-1,c0)&&wins(a1,b1,d-1,c1)
       :wins(a1,b1,d-1,c1)&&wins(a0,b0,d-1,c0)){good=true;break}
 }
 memo.set(key,good);return good;
}
const pass=wins(full,0n,12,11,true);
if(!pass) throw Error("dual depth");
```

## Composition and matching lower bound

For m free coordinates and r sectors, start by reading each free bit twice, with a third query on disagreement. After a detected lie use the noiseless strategies for all uncompleted factors. If all free pairs agree, decode sectors one at a time with the simultaneous tree. Each pre-lie sector costs at most 11, the sector spending the error costs at most 12, and each subsequent sector costs at most 7. Thus the worst case costs at most 2m+11r+1 (r>=1). Simulate any fourth query to a coordinate via the known majority, so three representatives suffice for multi-arc coordinates; the two singleton coordinates together need at most three physical repeats. An empty-A branch that still permits multiple candidates is decoded within the same twelve-query budget before moving on.

Neményi's lower bound applies: independent truthful adversaries demand 2m+11r; at the last necessary query flip the response, retaining both the true word and the eliminated alternative, and force a follow-up. With (m,r) equal to (7,1), (31,1), (37,2), (138,2), upper and lower bounds coincide.

## Archive parallels and an exact prime-lane test

* [Physical reread repair](https://github.com/eliottcassidy2000/math/blob/dbc00950d270f5b73b8ae1086a03f9ab03ec07b9/research/hardy-elliptic-one-lie-sharp-physical-rereads.md) prices named sites, not coordinate copies. The composition above retains that mark even after changing sector coordinates.
* [Circular-run contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md) separates fixed one-lie signature distance three from clean certification distance two. Here the third response is needed only once, selected by the transcript.
* [Actual-prime singleton lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/ffaa2697ef562a8b6edbab700d07dddf2c987669/concepts/exact-vs-noisy-traces/gilbreath-actual-prime-rank-marked-singleton-lanes.md) and the [width-sixteen census](https://github.com/eliottcassidy2000/abstract-structures/blob/d20f5bbb36529f699c0494239831de77de1e0ea2/concepts/exact-vs-noisy-traces/gilbreath-16-lane-prime-rank-witnesses.md) give the corresponding sharp raw-lane one-error test on actual consecutive-prime windows: deciding all-even versus any odd lane, with one wrong response and named rereads permitted, needs exactly **2n+1 adaptive reads** or **3n fixed reads** in each supplied rank phase. The truthful zero transcript must read each lane twice because all singleton rivals exist. Lie at the last second zero response and both the singleton and zero are still possible. Twice-per-lane with one tiebreak suffices on arbitrary tapes; the pairwise signature distance gives the fixed bound. Thus the n=16, lag 32 budgets are 33 adaptive and 48 fixed. This concerns the raw phase-conditioned lane oracle, not the integer Gilbreath wall or the further Euler-bank condition.

With [both coarse endpoint labels at width eight and lag 32](https://github.com/eliottcassidy2000/abstract-structures/blob/9f0a109a37c611d8771e8553eea1a82018c51d68/concepts/exact-vs-noisy-traces/gilbreath-prime-coarse-endpoint-pair-query-budget.md), unequal labels already prove nonzero without a raw read. At equal labels the named lanes pair up, and the observed zero and one-pair masks realize the same adversary on four logical bits in each rank/label fiber. Exactly 9 adaptive or 12 fixed reads suffice with rereads; without rereads each pair supplies only two physical sites and one error prevents exact identification of zero versus its singleton-pair rival.
