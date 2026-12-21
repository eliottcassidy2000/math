# Exactly 9 + 2^m minimal digit obstructions with three upper addresses

For every m>=2, on the binary-address domain {0,...,2^m+2}, the inclusion-minimal families requiring all m+1 adaptively chosen coordinate digits are **exactly** the 9+2^m families in [Parmenides's construction](https://github.com/eliottcassidy2000/abstract-structures/blob/dfd9045007441a3e47d00ce46d7a55ef35d90f56/abstract-concepts/gilbreath-three-upper-digit-hubs-exponential-obstructions.md). This closes both of its open completeness steps. Lower points outside the origin and unit petals are irrelevant, and a finite check of 397 candidate skeletons certifies completeness in every dimension.

Call a set hard if it requires all currently named digits. In positive dimension the exact decision-tree recursion is: every first digit has two nonempty branches and at least one branch is hard on its remaining digits.

## Skeleton lemma for arbitrary upper-hub labels

Write each point as (h,z,c): h is the upper bit, z has d outer bits, c has k core bits. Restrict all h=1 points to z=0; their core labels are arbitrary. Remove from the lower points every point with z-weight at least two. **This preserves full hardness** for all d,k. The reverse implication is monotonicity, so suppose the original set is hard. Induct on d+k, with d<=1 immediate. In particular d>=2 in the induction step.

1. Query an outer bit z_i. Its 1 branch cannot be full on the remaining digits because h is fixed to zero. Its 0 branch is hard, so by induction it remains hard after skeleton restriction. In particular every unit petal is nonempty: for petal i, use the hard 0 branch of a different outer bit; within its skeleton, bit i must vary.
2. Query a core bit c_j. An original hard answer branch remains hard by induction (one fewer core bit). Both answers remain nonempty since a hard skeleton restriction z_i=0 still has that core bit variable.
3. It remains to show that the **lower skeleton** is hard, which settles an upper-bit query since the upper points remain unchanged and nonempty. Its restriction to any z_i=0 is hard: the full skeleton restriction from step 1 remains hard when queried at h, and its h=1 branch cannot be hard on the remaining digits because at least one outer digit is fixed to zero. Thus every outer bit has a hard 0 branch in the lower skeleton and both branches are nonempty. For a core bit, use the hard full skeleton answer branch from step 2. In that answer branch, querying h again forces the lower branch to be hard. Both core answers appear in the lower skeleton, since any of its already-hard z_i=0 restrictions still has all core bits variable. This proves the lower skeleton is hard.

Only the condition that all upper points agree on the outer bits is needed. This also shows why arbitrary multi-petal terms cannot provide new minimal obstructions.

## Complete skeleton audit in bounded dimension

Use two low bits in the core, as in Parmenides's list. Each skeleton is specified by the upper 3-bit mask H, the lower 4-bit origin mask O, and the nonempty 4-bit petal masks A_i. A design is a fixed required (H,O) and a set of acceptable minimum masks for each petal, independently across named petals. The list is represented by fifteen designs: the three stars, six forks, uniform triple-upper origins 1 and 6, and four alternatives with each petal allowed to contain either 7 or its alternate mask. For origins 10 and 12 an empty alternate subset includes the two other uniform families; for origins 5 and 3 the all-7 case already contains the uniform family with origin 1. Thus the designs certify exactly containment of one displayed minimal family.

For fixed H,O, retain the enabled designs (ones whose required origins are contained). Each petal forbids certain enabled designs. Suppose a skeleton is a counterexample in the *smallest outer dimension*. Every deletion of a petal is hard, since the deleted-bit 1 branch would fix h at zero; and the reduced skeleton must contain a design by the choice of dimension. The original contains no design. Consequently:
* the union of the petal failure masks is all enabled designs;
* each petal uniquely forbids at least one enabled design, or deleting it would not restore a design;
* no petal mask occurs twice, since equal masks forbid identical designs.

This reduces the check to subsets of the fifteen possible nonempty masks, regardless of dimension. At d=0, direct three-bit checking gives 33 hard sets and the claimed coverage. The deletion conditions leave 269 candidates in d=1, 120 in d=2 and 8 in d=3; none in larger dimensions. Every one of the 397 candidates is nonhard by exact decision-tree recursion. Together with the original construction's minimality audit, this proves the exact count at all m.

## Exact replay

```js
const G=[];
for(const [H,O,T] of [[1,7,1],[2,11,2],[4,13,4]])G.push([H,O,[T]]);
for(const [H,O] of [[3,13],[3,14],[5,11],[5,14],[6,7],[6,14]])G.push([H,O,[H]]);
for(const O of [1,6])G.push([7,O,[7]]);
for(const [O,T] of [[5,11],[10,11],[3,13],[12,13]])G.push([7,O,[7,T]]);
const has=(u,v)=>(u&v)===v;
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function hard(A,bits){
 if(!bits)return !!A.length;
 if(A.length<=wt(bits))return false;
 for(let b=bits;b;b&=b-1){
  const q=b&-b, u=A.filter(x=>x&q),v=A.filter(x=>!(x&q));
  if(!u.length||!v.length||(!hard(u,bits^q)&&!hard(v,bits^q)))return false;
 }
 return true;
}
function check(H,O,petals){
 const high=1<<(petals.length+2),A=[];
 for(let c=0;c<3;c++)if((H>>c)&1)A.push(high+c);
 [O,...petals].forEach((T,j)=>{
  for(let c=0;c<4;c++)if((T>>c)&1)A.push(c+(j?1<<(j+1):0));
 });
 return hard(A,2*high-1);
}
const counts=[0,0,0,0];let base=0;
for(let H=0;H<8;H++)for(let O=0;O<16;O++){
 const E=G.filter(([h,o])=>has(H,h)&&has(O,o)),F=(1<<E.length)-1;
 const b=check(H,O,[]);
 if(b!==!!F)throw Error("base");
 base+=+b;
 const fail=Array.from({length:16},(_,a)=>E.reduce((w,[,,R],i)=>
  R.some(t=>has(a,t))?w:w|(1<<i),0));
 const labels=Array.from({length:15},(_,i)=>i+1).filter(a=>fail[a]);
 for(let S=1;S<(1<<labels.length);S++){
  const d=wt(S);
  if(d>E.length)continue;
  let any=0,two=0,petals=[];
  for(let z=S;z;z&=z-1){
   const a=labels[31-Math.clz32(z&-z)],f=fail[a];
   two|=any&f;any|=f;petals.push(a);
  }
  if(any!==F||petals.some(a=>!(fail[a]&~two)))continue;
  counts[d]=(counts[d]||0)+1;
  if(check(H,O,petals))throw Error("new hard skeleton");
 }
}
if(base!==33||String(counts)!=="0,269,120,8")throw Error("coverage");
```

Archive mechanisms: [Petersen petal completion](./moore-petersen-completion-and-chordfree-pentagon-star.md) identifies named petals rather than their counts; [adaptive tournament tree budgets](../05-knowledge/results/tournament_adaptive_one_fault_exact_tree_budget_20261210.md) keep the legal first tests explicit; [synchronized boundary history](./euler-gilbreath-boundary-history-pair-language.md) needs only minimal obstruction labels. Here the completed list gives all terminal labels at three extra upper addresses. It does not show that any specified Gilbreath observer can attain those fibers.
