# Exact opposite-group obstruction for losing at most two disagreements

At the [finite marked Rule 30 pivot](rule30-worst-phase-lag-exact-fixed-rate.md), let H=65,536, Q=H/2 and B the H-periodic disagreement indicator at separation 65,535. Its support has size 16,339 and is disjoint from its translate by Q. [Euler’s opposite-pair construction](https://github.com/eliottcassidy2000/math/blob/b2a83e4f632a03aebcd6c923a5efecd99d6e9d9f/research/rule30-opposite-pair-deletions-near-full-bank.md) upper-bounds the distance lost by grouping omitted offsets in opposite pairs.

**New exact triple test.** Any three distinct offset classes with no opposite pair are simultaneously hit by B in some starting phase. Conversely any opposite pair prohibits a simultaneous hit. Consequently losing at most two worst-lag disagreements is possible **iff** all omitted classes occupy at most two groups modulo Q. This classifies the optimum at two, three, and four omissions, and implies that five and six omissions necessarily cost three. Euler’s grouping attains three there. In particular the exact maximum retained distances for k=1,…,6 omitted classes are
```
16338, 16338, 16337, 16337, 16336, 16336.
```
For k=2 the optimal deletions are the Q full opposite pairs; for k=3 there are 4 binom(Q,2), and for k=4 there are binom(Q,2). These are about the **full 65,536-read parent**, not the sparse 64-read dyadic bank. For k≤6 the next phase lag has 8,081 more full disagreements and never limits the construction. No optimum is asserted for k≥7.

## Exact bitset replay

Normalize a putative triple by translating one member to zero. Of any two nonopposite members, exchange which is translated to zero if necessary to make their positive separation a lie in 1,…,Q−1. At each such a, consider all t with B(t)=B(t+a)=1. The admissible third shifts are the union of B−t over those t. The **only** excluded shifts are Q and a+Q, precisely the opposite choices for the first two members. The program computes the union as a bitset of 2,048 words. It premarks the two forbidden bits and stops only when the entire bitset is covered, so no sample or frequency assumption certifies a shift. The exact replay used 1,401,591 shifted support additions, at most 87 per a, with no uncovered admissible shift.

~~~js
const N=1<<17,H=N>>1,Q=H>>1,mask=H-1,M=H>>>5,scale=M-1;
const W=new Uint8Array(N);let x=1n;
for(let t=0;t<N;t++){W[t]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
const B=Uint8Array.from({length:H},(_,i)=>W[i]^W[(i+H-1)&(N-1)]);
const base=new Uint32Array(M),cover=new Uint32Array(M),supp=[];
for(let t=0;t<H;t++)if(B[t]){
 if(B[(t+Q)&mask])throw Error("opposite");
 base[t>>>5]|=1<<(t&31);supp.push(t);
}
if(supp.length!==16339)throw Error("weight");
let seed=5241783,most=0,uses=0;
function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;}
for(let a=1;a<Q;a++){
 cover.fill(0);cover[Q>>>5]|=1<<(Q&31);const p=a+Q;cover[p>>>5]|=1<<(p&31);
 let left=M,used=0;const start=rnd()%supp.length;
 for(let i=0;i<supp.length&&left;i++){
  const t=supp[(start+i)%supp.length];if(!B[(t+a)&mask])continue;used++;
  const k=t>>>5,b=t&31,inv=32-b;
  for(let j=0;j<M;j++)if(cover[j]!==0xffffffff){
   const v=(cover[j]|(b===0?base[(j+k)&scale]:
      (base[(j+k)&scale]>>>b)|(base[(j+k+1)&scale]<<inv)))>>>0;
   cover[j]=v;if(v===0xffffffff)left--;
  }
 }
 if(left)throw Error("uncovered shifts at "+a);
 uses+=used;most=Math.max(most,used);
}
if(uses!==1401591||most!==87)throw Error("replay");
~~~

The triple result is an example in which higher-order agreement does not require a new forbidden configuration beyond the pairwise seams. In the distinct six-coordinate puncture problems, pairs alone can fail to predict legality. Neither statement extends automatically to four-fold intersections of B or to other cellular automata.
