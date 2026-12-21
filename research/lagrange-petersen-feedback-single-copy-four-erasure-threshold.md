# Six-name Petersen feedback does not need copies until the fourth erasure

The [physical mixed-fault bank](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-petersen-slab-physical-mixed-erasure-budget.md) supplies three physical copies of every two-name question. The following imposes a stronger constraint: along any run, a logical pair can be asked only once, including an erased attempt. This is the adaptive counterpart of the [simple optimal fixed banks](https://github.com/eliottcassidy2000/math/blob/45220562c614d4e840e6749a3c3a53982e5f4464/research/lagrange-six-name-nine-read-graphs-and-automorphism-towers.md). The [even-pool adaptive concept](https://github.com/eliottcassidy2000/abstract-structures/blob/338e31791a5bf441ee9b6c4d7ddac514b2fa7159/concepts/curvature-and-duality/even-pool-adaptive-first-branch-prime-families.md) supplies the continuation-volume test used for pruning.

**Result.** With one wrong reply and up to three flagged erasures, the exact adaptive budgets remain 6+s for the name and 7+s for the name plus sign, even with one copy per pair. At four erasures, the one-copy budgets are **11 and 12**, respectively, but two copies restore **10 and 11**. The fault mix, not calibration, is what forces the first repeat. With two wrong replies and up to two erasures, one copy also suffices at **9+s and 10+s**, respectively. With no wrong replies and up to four erasures one copy suffices at **3+s and 4+s**.

The lower bounds up to the fourth-erasure surcharge are the known adaptive un-erased minima (3/4, 6/7, 9/10 for zero, one, and two lies), plus the ability to erase the first s attempts. The extra-read lower bounds at (one wrong, four erased, one copy) are exhaustive finite recurrences, not a transcript-count claim.

## Recurrence

The state records the sets A_k of candidate labels with exactly k discrepant nonerased replies, the number t of attempts left, the number h of erasures left, and the multiplicity vector u of queries used. If a pool p gives a yes, next A_k is the union of A_k intersected with p and A_(k−1) outside p; no interchanges p and its complement. Erasure changes no candidate set. Every branch uses one copy of the selected pool. With names and sign, p contains the two named positive labels and the four complementary negative labels. Every legal nonconstant even pool on six names is a pair or its complement, and complementing the recorded binary answer does not change the allowed faults.

The recurrence accepts a node only if some unused query succeeds on every allowed branch. It terminates on at most one surviving label. For pruning, first let the adversary erase h attempts, and use the standard disjoint volume bound on the remaining t−h binary replies. Thus the displayed algorithm certifies both winning and losing states. The 15-coordinate counter uses a base-(cap+1) encoding; there is no forbidden-repetition ambiguity between complementary reads.

## Replay

~~~js
function feasible(signed,q,e,h,cap){
const L=signed?12:6,F=(1<<L)-1,Q=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++) {
 const a=(1<<i)|(1<<j);Q.push(signed?a|((63^a)<<6):a);
}
const pc=Array(F+1).fill(0);for(let x=1;x<=F;x++)pc[x]=pc[x>>1]+(x&1);
const C=(a,b)=>b<0||b>a?0:b===0?1:C(a-1,b-1)+C(a-1,b);
function vol(t,k){let v=0;for(let i=0;i<=k;i++)v+=C(t,i);return v;}
const seen=new Map(),powers=Q.map((_,i)=>(cap+1)**i);
function rec(A,t,h,u){
 if(pc[A.reduce((a,b)=>a|b,0)]<=1)return 1;
 if(t<h||A.reduce((z,x,k)=>z+pc[x]*vol(t-h,e-k),0)>2**(t-h)||!t)return 0;
 const key=[...A,t,h,u].join(",");if(seen.has(key))return seen.get(key);
 const opts=[];
 for(let j=0;j<Q.length;j++)if(Math.floor(u/powers[j])%(cap+1)<cap){
  const p=Q[j],m=F^p;
  const B=A.map((x,k)=>(x&p)|((A[k-1]||0)&m));
  const D=A.map((x,k)=>(x&m)|((A[k-1]||0)&p));
  const w=X=>X.reduce((z,x,k)=>z+pc[x]*vol(t-1-h,e-k),0);
  if(Math.max(w(B),w(D))<=2**(t-1-h))opts.push([Math.abs(w(B)-w(D)),j,B,D]);
 }
 opts.sort((a,b)=>a[0]-b[0]);
 for(const [,j,B,D] of opts){
  const u1=u+powers[j];
  if(rec(B,t-1,h,u1)&&rec(D,t-1,h,u1)&&(!h||rec(A,t-1,h-1,u1))) {seen.set(key,1);return 1;}
 }
 seen.set(key,0);return 0;
}
return [rec([F,...Array(e).fill(0)],q,h,0),seen.size];
}
const check=(sg,q,e,h,c,answer)=>{
 if(feasible(sg,q,e,h,c)[0]!==answer) throw Error([sg,q,e,h,c,answer]);
};
for(const sg of [false,true]){
 const b=Number(sg);
 for(let h=0;h<=4;h++)check(sg,3+b+h,0,h,1,1);
 for(let h=0;h<=3;h++)check(sg,6+b+h,1,h,1,1);
 for(let h=0;h<=2;h++)check(sg,9+b+h,2,h,1,1);
 check(sg,10+b,1,4,1,0);
 check(sg,11+b,1,4,1,1);
 check(sg,10+b,1,4,2,1);
}
~~~

One logical pool can be assigned one fixed physical copy everywhere in the tree, or two fixed copies taken in order of use in the two-copy regime. Distinct pairs are distinct physical pools. Thus no successful path requires a physical reread. This statement does not cover the distinct six-name cubic gauge classification or larger slabs.
