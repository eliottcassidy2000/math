# Rule 30 at pivot 41: exact adaptive budgets for two lies and mixed faults

**Two unflagged wrong replies require exactly 26 adaptive queries.** The replay below verifies a genuine single-pivot decision tree using no repeated offset even modulo the half-period. It also gives exactly 27 queries for two wrong replies plus one flagged erasure when repetition is forbidden modulo the *full* period, by the antipodal substitution explained below.

## Two-lie state and certificate

For k future answers and sets A,B,C of phases that need zero, one, or two lies to match the current transcript, the binary volume is

    W=(1+k+binom(k,2))|A|+(k+1)|B|+|C|.

For a prospective offset let a,b,c denote the numbers whose truthful bit is 1 in A,B,C respectively. The yes child has volume k|A|+|B|+binom(k−1,2)a+(k−1)b+c; the no child has volume W minus that. The count follows by Pascal's identity or direct bookkeeping of each possible reply. We search only splits with both child volumes at most 2^(k−1), and verify both children, continuing until the possible phase is unique or the transcript is impossible. The volume condition alone is not assumed sufficient for physical Rule 30 probes. Rank the available choices by proximity to a balanced split, use a fixed seeded search, and keep a forbidden-offset register along each path. Antiperiodicity translates the two root-answer branches into each other with all answers complemented; it preserves the number of lies.

The replay checked **19,567,863 internal nodes** under one root answer, making **67,748,147 candidate evaluations** and requiring no backtracking. The maximum depth, counting the root, is 26. Going from depth 26 to 25 is impossible even with unrestricted adaptive binary questions: for each phase the specified sets of at most two flipped positions give 1+25+binom(25,2)=326 different padded transcripts, because the earliest flip index on which two specifications differ occurs before their question paths can diverge. At 131072 phases their total exceeds 2^25. This argument applies to an algorithm that stops early by padding its transcripts.

## Combined one lie and one erasure, and the two-lie extension

The lower bound for mixed faults generalizes by putting the flagged erasure first, leaving either the one-lie or two-lie problem intact. The antipodal fallback handles the single erasure without increasing the number of simulated lies. Applying it to the 26-tree proves the 27 upper bound and hence exactness. The same argument gives a count of 26+e physical probes for two lies and e flagged erasures if distinct physical offsets from additional periods are allowed.

## The 23-budget one-lie case in detail

At the period-131072 Rule 30 pivot −41, combine [Euclid's exact one-lie tree](https://github.com/eliottcassidy2000/abstract-structures/blob/1304aa6d6f062fdff8c179d86911d660289235f0/abstract-concepts/rule30-adaptive-one-lie-exact-phase-budget.md) with the [antipodal recovery for a flagged erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/6016eec21fe32b7ce26f813b4502d8243c2740cc/abstract-concepts/rule90-adaptive-faults-arbitrary-phase-labels.md). When the adversary is allowed both one unflagged wrong reply and one flagged erasure, the exact adaptive budget is **23**, with no repeated offset modulo the **full** period. The proof does not give 23 under the stronger prohibition on querying equivalent offsets modulo the half-period.

For the upper bound run the verified 22-probe one-lie tree. If a reply to s is erased, immediately ask s+65536 modulo 131072 and complement the answer before forwarding it to the tree. If that second answer is wrong, its complement is wrong too, and it spends the one lie in the simulated stream. If the lie is elsewhere, the simulated stream still contains just that one lie. Each tree path uses any half-period class at most once, so the complementary emergency probe is genuinely new modulo the full period. The same proof with multiple full periods as distinct physical probes gives 22+e for e flagged erasures and one unflagged lie, without restricting offsets modulo the full period.

For the lower bound spend the erasure on the very first probe. Thereafter at most one unflagged reply can still be wrong, and all 131072 phases remain possible. Pad to a fixed depth if needed. A phase has k+1 distinct transcripts of k binary replies (truthful or one lie at a named index), even with feedback, and those transcript sets must be disjoint across phases. As 131072·22>2^21, 21 remaining reads do not suffice.

At the matching Rule 90 square-wave pivot the combined fault still cannot be handled with any bank or adaptive rule avoiding repeated full-period offsets. Choose two adjacent phases. They disagree on just two physical offset classes. Erase the first differing read and, if the second is queried, let the common transcript agree with one phase there and spend one lie on the other. Every subsequent query is the same for both because the transcript agrees. This leaves the exact Rule 30 versus Rule 90 separation intact under mixed faults. It is a statement about finite phase readout, not about either automaton's moving center.

## Replay for the 26-query two-lie tree

```js
const N=131072,L=N/2,mask=N-1,w=new Uint8Array(N);let x=1n;
for(let i=0;i<N;i++){w[i]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
for(let i=0;i<L;i++)if(w[i]===w[i+L])throw Error("antiperiod");
let state=65621,checks=0,nodes=0,backtracks=0,dead=null,maxDepth=0,early=0;
function rng(){state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0;}
const used=new Uint8Array(L);used[0]=1;
function solve(A,B,C,k,depth){
 if(A.length+B.length+C.length<=1){maxDepth=Math.max(depth,maxDepth);return true;}
 const W=(1+k+k*(k-1)/2)*A.length+(k+1)*B.length+C.length;
 if(k===0||W>2**k)throw Error("invalid volume");
 const cap=2**(k-1),lower=W-cap,target=W/2,tol=Math.max(.5,Math.floor(W/180)),F=(k-1)*(k-2)/2,G=k-1,X=k*A.length+B.length;
 if(k<=2&&(A.length>0&&A.length+B.length+C.length>1)){if(!dead)dead=[k,depth,A.length,B.length,C.length];return false;}
 const t0=rng()&(L-1),step=(rng()&(L-1))|1,tryLimit=k<=7?180:1300;
 let s=t0,best=-1,bestDiff=Infinity,attempts=0;
 function recurse(s){
  const P=[[],[]],Q=[[],[]],R=[[],[]];
  for(const a of A){const b=w[(a+s)&mask];P[b].push(a);Q[b^1].push(a);}
  for(const a of B){const b=w[(a+s)&mask];Q[b].push(a);R[b^1].push(a);}
  for(const a of C)R[w[(a+s)&mask]].push(a);
  used[s]=1;nodes++;const ok=solve(P[0],Q[0],R[0],k-1,depth+1)&&solve(P[1],Q[1],R[1],k-1,depth+1);used[s]=0;
  if(!ok)backtracks++;return ok;
 }
 for(let j=0;j<tryLimit;j++,s=(s+step)&(L-1)){
  if(used[s])continue;
  let a=0,b=0,c=0;
  for(let i=0;i<A.length;i++)a+=w[(A[i]+s)&mask];
  for(let i=0;i<B.length;i++)b+=w[(B[i]+s)&mask];
  for(let i=0;i<C.length;i++)c+=w[(C[i]+s)&mask];
  const weight=X+F*a+G*b+c;checks++;
  if(weight<lower||weight>cap)continue;
  const diff=Math.abs(weight-target);
  if(diff<=tol){if(recurse(s))return true;if(++attempts>=6)break;}
  else if(diff<bestDiff){bestDiff=diff;best=s;}
 }
 if(best>=0&&recurse(best))return true;
 if(!dead)dead=[k,depth,A.length,B.length,C.length];
 return false;
}
const A=[],B=[];for(let i=0;i<N;i++)(w[i]?B:A).push(i);
const ok=solve(A,B,[],25,1);
if(!ok||checks!==67748147||nodes!==19567863||backtracks!==0||dead!==null||maxDepth!==26)throw Error(JSON.stringify({ok,checks,nodes,backtracks,dead,maxDepth}));
console.log({ok,checks,nodes,backtracks,maxDepth});
```
