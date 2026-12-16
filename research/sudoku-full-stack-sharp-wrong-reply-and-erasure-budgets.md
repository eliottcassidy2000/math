# Sharp wrong-reply budgets for the 343-state Sudoku stack

This extends the [three-adaptive/four-fixed truthful result](https://github.com/eliottcassidy2000/math/blob/b3ff2520f85e51d0ce5fb1182b9006b54ea851d2/research/sudoku-stack-full-tiling-three-adaptive-four-fixed.md) in exactly the same 81-query bank. An input names the entire multiset shadow of three columns in one stack, not the cell order. Each of three residue fibers is 000 or one of the six permutations of 1,2,3; all 343 stacks are realizable. A query names a column and three complement partners, and returns one of the 20 tiling orbit labels.

With one arbitrarily corrupted answer, the optimum is **six adaptive or eight fixed** reports. More generally, with e wrong replies and z known erasures let D=2e+z+1. The exact fixed budget for D≥2 is ceil(3 ceil(3D/2)/2), and for D=1 it is four. Thus the first budgets at distances 1 through 7 are 4,5,8,9,12,14,17.

## Fixed lower bound and matching construction

For any first-fiber complement marker m and any two columns i,j, choose two stacks with just the first fiber active, differing by swapping the two colors other than m between i and j. A report at either changed column cannot see this swap if its first marker is m: that color swap is the reflection there. Let d_(i,m) count the reads on i whose first marker is not m. Distance D implies d_(i,m)+d_(j,m)≥D. Summing all three column pairs gives Σ_i d_(i,m)≥ceil(3D/2). Sum over m; each query is counted twice. This proves the lower bound even when the other two gauge choices vary arbitrarily.

For the upper bound use only constant gauges (m,m,m). Make a 3×3 array d indexed by column, marker. Put n_i=Σ_m d_(i,m)/2 and take n_i−d_(i,m) copies of gauge m on i. Use:
- D=2k, k even: all entries k.
- D=2k, k odd: all entries k except one marker column is (k−1,k+1,k+1).
- D=2k+1, k even and k≥2: all entries k+1 except diagonal k.
- D=2k+1, k odd: all entries k+1 except the first two entries of the first row are k.

The row sums are even, the multiplicities are nonnegative, and they sum to the claimed bound. Any nonidentical stacks differ in at least two columns. Under a constant gauge, every changed fiber must have XOR displacement equal to that gauge's marker if its column report collides: in the encoded pair, the orbit can only move a state by 00 or 11, and decoding identifies the latter displacement with the marker. Thus at most one gauge can hide any changed column. If just two columns differ, the physical changes are swaps of two colors in each changed fiber, so both columns have the same displacement vector, and one common marker is the only possible collision in either. The pair inequality gives D. If three columns differ, Σ_i min_m d_(i,m)≥D in each listed array. For one lie this construction uses two gauges at one column and all three at each other column. Since the three stacks of a board can independently realize arbitrary fine patterns, the fixed board-wide counterpart is three times the single-stack budget: restrict to differences in a single stack for the lower bound, and use the bank on each for the upper bound. In particular one wrong answer anywhere costs 24 fixed reports for complete board-shadow reconstruction.

## Exact adaptive replay

By permuting columns and independently renaming the three triple marks of each residue fiber, any first query is equivalent to query 0, up to the naming of replies and queries. Encode a history by (A,B), the disjoint sets of candidates with zero and one previous disagreements. On reply x to q, update to (A_x, B_x ∪ (A minus A_x)). Correctness at a leaf requires at most one candidate. The volume pruning counts 1+19r continuations for each state in A and one for each in B, padding an early stop with ignored reports. With one query left a nonsingleton and unspent lie cannot be separated. With two left and two candidates in A, one can match their transcripts by spending at most one lie each. With two left and A a singleton, the first query must separate it from every spent candidate: otherwise on the shared first reply the remaining free lie prevents distinguishing them. The recursion below checks all 81 queries and 20 outcomes, not just binary replies.

Build S and Q using the code in the [truthful stack proof](https://github.com/eliottcassidy2000/math/blob/b3ff2520f85e51d0ce5fb1182b9006b54ea851d2/research/sudoku-stack-full-tiling-three-adaptive-four-fixed.md), then run:
~~~js
const U=S.map((_,i)=>i), labels=[...new Set(Q[0])].sort((a,b)=>a-b), memo=new Map();
function solve(A,B,r){
 if(A.length+B.length<=1)return -1;
 if(!r||(A.length&&r===1)||(A.length>1&&r===2)||
    A.length*(1+19*r)+B.length>20**r)return -2;
 const key=r+"|"+A+"|"+B;
 if(memo.has(key))return memo.get(key);
 let answer=-2;
 if(!A.length&&r===1){
   const j=Q.findIndex(q=>new Set(B.map(i=>q[i])).size===B.length);
   if(j>=0)answer=j;
 } else for(let j=0;j<Q.length;j++){
   const q=Q[j];
   if(r===2&&A.length===1&&B.some(i=>q[i]===q[A[0]]))continue;
   if(labels.every(x=>solve(A.filter(i=>q[i]===x),
     B.filter(i=>q[i]===x).concat(A.filter(i=>q[i]!==x)).sort((a,b)=>a-b),r-1)!==-2)){
     answer=j;break;
   }
 }
 memo.set(key,answer);return answer;
}
const branch=x=>[U.filter(i=>Q[0][i]===x),U.filter(i=>Q[0][i]!==x)];
if(solve(...branch(1),4)!==-2)throw Error("five-query lower bound");
const policy=labels.map(x=>solve(...branch(x),5));
if(policy.join()!=="0,9,0,3,0,0,3,0,9,0,0,9,0,3,0,0,3,0,9,0")
  throw Error("six-query policy");
~~~
The lower-bound branch is a possible truthful first report. The upper bound handles every possible first report, regardless of whether it was the lie. Repeated queries are allowed (but only one answer across the transcript may be wrong). This prices exact reconstruction, not validity alone, a pooled mod-27 read, or a general Sudoku solver.
