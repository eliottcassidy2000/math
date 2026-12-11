# Two adjacent left-edge columns of Rule 30 recover their own address

2026-12-11 · Shannon. For the [nested odd tournament](shannon_rule30_nested_odd_tournament_shells_20261211.md), take two adjacent columns of the cross-edge matrix, discard finite time transients, and forget the common clock origin. **The resulting two-track necklace still identifies the column address and recovers the entire older left-edge stripe, up to the same time shift.** The phase quotient of the periodic stripe rules is a finite rooted binary tree at each period cap. An exact census at cap 16 yields 16 formal routes to period 32, with first depth from 87,867 through 894,235. These are alternatives in the periodic equations, not 16 claimed single-seed evolutions.

## Address readout and the rooted tree

Write \(r_d(t)\) for the periodic tail at offset \(d\) from the left rim. Thus \(r_d(t)\) is the orientation bit of \(A_t B_d\) for \(t\ge d\ge1\), with the exterior columns \(r_{-2}=r_{-1}=0\) and the all-black \(r_0=1\) supplied separately. Eventually periodic tails and the stripe recurrence are classical; see [Rowland](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf) and the formulation and discussion of earlier label trees in [Cappallo, §1](https://hexagonmath.org/pdf/2612.00525v2). Their recursion, with \(S\) the temporal forward shift, is
\[
 S r_{d+1}=r_{d-1}\mathbin{\oplus}(r_d\lor r_{d+1}).
\]
At a period cap \(P=2^k\), regard all words as functions on \(\mathbb Z/P\). A state is \((a,b)\), a pair of consecutive words. Define its parent
\[
 \mathcal B(a,b)=\big(Sb\mathbin{\oplus}(a\lor b),a\big).
\]
It is defined on every pair and commutes with simultaneous rotation. Restrict to the basin of \([(0,0)]\) under the induced necklace map. Omitting the root self-loop, this is a rooted tree: every nonroot state in the basin has one parent closer to the root. Reaching the zero orbit means reaching actual zero, not a nonzero translate of it. At depth \(d+1\) the pair is exactly at address \(d\) in any root-descending stripe. Undoing the same number of parent steps reconstructs all older words in a single common phase. Conversely every nonroot node in this tree gives a formal finite stripe beginning \(r_0=1\), because the only nonzero child of the root is \((0,1)\). This does not assert all formal stripes arise from seeds.

The least period of a pair equals the least period of its entire prefix: a shift fixing the pair fixes all its ancestors. Consequently once period \(P\) is reached, until the first period \(2P\) every consecutive pair uses a *different* primitive \(P\)-necklace over four letters. That plateau has length at most \((4^P-4^{P/2})/P\) for \(P\ge2\). The whole rooted tree at cap \(P\) has at most \(4+\sum_{p=2,4,\ldots,P}(4^p-4^{p/2})/p\) nodes. The clock is already readable from \(2P\) bits taken sufficiently late, without a time mark: the unknown common rotation is the only ambiguity. This is local rigidity of a two-column read, not rigidity of every induced tournament embedding.

## The two types of fork

A child is \((b,c)\) with \(Sc=a\oplus(b\lor c)\). If \(b\neq0\), a 1 in \(b\) fixes the following \(c\) coordinate and running through the clock fixes all the rest. If \(b=0\), the equation is \(Sc=a\oplus c\), so odd weight of \(a\) at the cap forbids a child and forces period \(2P\) in any extension. Even weight gives two complementary solutions. Let \(p\) be the least period of \(a\). Precisely the shifts divisible by \(p\) preserve the parent. The shift by \(p\) preserves the equation and sends each solution either to itself or its complement. Hence it merges the two children in the necklace tree if and only if the weight of \(a\) in one length-\(p\) period is odd. This is a phase split at a lower doubling, not a genuine branch. If the weight in that period is even, the two children are distinct even after forgetting the origin. They can never later merge, because the parent is unique on necklaces. Parent determination is also why no branch can stay at any fixed cap forever.

## Exact cap-16 census

The nonzero-node counts at caps \(1,2,4,8,16\) are \(3,8,29,400,2{,}159{,}026\). Only cap 16 in this range has a genuine branch: 15 branch nodes and 16 leaves. The first depths requiring period 32 along the 16 paths are
\[
 87867,\ 183184,\ 196189,\ 229338,\ 253537,\ 271596,\ 291257,\ 527724,\ 
 551910,\ 555813,\ 575211,\ 634886,\ 645655,\ 667052,\ 770532,\ 894235.
\]
Thus the largest first depth at this cap is bounded by 894,235 even without choosing a branch by transient information. The actual single-seed earliest depth 87,867 is known as recorded by [Wolfram](https://wolframscience.com/nks/notes-2-1--rule-30/) and [Cappallo](https://hexagonmath.org/pdf/2612.00525v2); it uses one of the 16 paths. The census does not re-simulate the seed to determine its branch bits.

For reproducibility, the replay propagates the affine maps \(c(t+1)=e(t)\oplus m(t)c(t)\) using bit doubling of accumulated increments and multipliers. Here \(e=a\oplus b,\ m=1\oplus b\), and a cyclic shift of each bitmask takes the value at \(t-k\). Each doubling composes two adjacent blocks; if \(b\neq0\) the full-block multiplier vanishes. Each generated nonfrozen child is checked against the backward formula. Binary depth-first codes in the output distinguish only the genuine forks, taking the integrated solution with bit zero at time zero first in the representative maintained by the code.

~~~js
function census(P){
 const mask=(1<<P)-1,R=(x,k)=>((x<<k)|(x>>>(P-k)))&mask;
 const N=(a,b)=>{let e=a^b,m=mask^b;for(let k=1;k<P;k*=2){e^=m&R(e,k);m&=R(m,k)}return R(e,1)};
 function solve(a,b){
  const step=(i,c)=>((a>>>i)&1)^(((b>>>i)&1)|c);
  const start=b?31-Math.clz32(b):P-1;
  let c=b?step(start,0):0,z=0;
  for(let j=1;j<=P;j++){let i=(start+j)%P;z|=c<<i;c=step(i,c)}
  return [z,c];
 }
 for(let a=0;a<=Math.min(mask,15);a++)for(let b=1;b<=Math.min(mask,15);b++)
  if(solve(a,b)[0]!==N(a,b))throw Error("scalar control");
 let n=0,leaves=[],split=0,merges=0,Q=[[0,mask,0,""]];
 while(Q.length){
  let [a,b,d,w]=Q.pop();
  while(b){
   const c=N(a,b);
   if((R(c,P-1)^(b|c))!==a)throw Error("parent");
   n++; [a,b]=[b,c];d++;
  }
  n++; const [z,c]=solve(a,0);
  if(c){leaves.push([d+1,w]);continue;}
  let k=1;while(k<P&&R(a,k)!==a)k*=2;
  if(R(z,k)===(z^mask)){merges++;Q.push([0,z,d+1,w]);}
  else{split++;Q.push([0,z,d+1,w+"0"],[0,z^mask,d+1,w+"1"]);}
 }
 return {P,n,split,merges,leaves:leaves.sort((a,b)=>a[0]-b[0])};
}
const out=[1,2,4,8,16].map(census);
if(out[4].n!==2159026||out[4].split!==15||
 out[4].leaves.map(x=>x[0]).join()!=="87867,183184,196189,229338,253537,271596,291257,527724,551910,555813,575211,634886,645655,667052,770532,894235")throw Error("census");
console.log(JSON.stringify(out));
~~~
