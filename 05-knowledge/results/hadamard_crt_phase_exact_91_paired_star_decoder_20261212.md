# 91 is the exact two-lie cost for 78 physical phase bits

The [90-probe obstruction](hadamard_crt_subcube_two_liars_imperfect_sphere_at_78_20261212.md) and [Littlewood's 92-probe template](https://github.com/eliottcassidy2000/math/blob/8bb4cfadaee2ffde0d30c94953c32d70f060a085/05-knowledge/results/littlewood_crt_phase_two_lie_92_upper_alphabetic_tree_20261212.md) leave one query. It can be removed: use the same alphabetic proposal tree, but **do not separately verify the proposal**. Keep the two possible centers together and decode the resulting paired stars by a finite exact recursion. The 91 result concerns the physical reflected-digit family where each subcube test is one actual raw triple probe.

## Compressed state after the proposal

Initially use 78 singleton reads and translate the recorded word to the all-zero tentative word. The actual error set has size at most two. The alphabetic tree searches the least error index (78 means none); its 79 leaves are the original 64 six-bit leaves with the last 15 split once. Run these threshold queries honestly as a protocol, but permit errors in their replies. At a recorded leaf i<78 the surviving words must be:
- the zero center, allowance 2 minus the recorded path's Hamming distance from the truthful sentinel path **responses to those same queries**;
- the center {i} with allowance one;
- clean pairs {i,j}, j>i, since a pair already spent both lies in the scan and has to follow its truthful path;
- clean singletons {j} for j≠i with exactly one disagreement against the recorded comparisons.

At the sentinel the allowance-two center is zero, all other surviving words are clean singletons, and there are no clean pairs. Labels with a negative allowance are absent. For fixed i keep three counts of the side indices j: a for a clean pair {i,j} alone, b for a clean singleton {j} alone, d for indices supporting both. Keep the two center allowances e,f distinct from the clean side counts, even when a center itself becomes clean. This five-integer state retains enough information to instantiate every listed query on arbitrary representatives of the corresponding index types.

## Exact physical recurrence

A subcube that only requires zeros, without fixing i, includes both centers and any selected side-index groups. A subcube fixing i=1 includes only its center and a chosen subset of pairs; fixing i=0 analogously keeps only zero and a chosen subset of singletons. For double groups whose other side is omitted, the retained candidate moves to the appropriate single group on the opposite reply. Asking that a specified side coordinate is one selects its group and neither center; additionally fixing i selects just one member of a double group. These operations are actual conjunctions, not arbitrary subsets. For each legal split the two branches keep the honest groups, while any center excluded by the answer loses one remaining lie. The usual binary transcript-volume bound prunes states that cannot finish. All recursion goes to a strictly smaller remaining depth. Returning true therefore supplies a constructive decoder: choose the first successful split and realize it with any matching side indices. No optimality of the finishing recursion is needed for the upper bound.

Below is a self-contained exact finite proof of feasibility. It tests all 79 proposal leaves at residual depth 13 minus the proposal length, uses only integer recurrences, and visits 621 nontrivial memo entries. Each proposed action is a physical subcube query, so all histories of at most two false replies are included, not just histories following a correct proposal.

```js
function Can(){
 const memo=new Map();
 const vol=(x,t)=>x<0?0:x===0?1:x===1?1+t:1+t+t*(t-1)/2;
 const solve=(a,b,d,e,f,t)=>{
 const n=a+b+2*d+(e>=0)+(f>=0);
 if(n<=1)return true;
 if(t<1||a+b+2*d+vol(e,t)+vol(f,t)>2**t)return false;
 const key=[a,b,d,e,f,t].join(",");if(memo.has(key))return memo.get(key);
 let v0=vol(e,t-1),v1=vol(f,t-1),m0=vol(e-1,t-1),m1=vol(f-1,t-1),cap=2**(t-1);
 function test(a1,b1,d1,a0,b0,d0,ye,yf){
   if(a1+b1+2*d1+(ye?v0:m0)+(yf?v1:m1)>cap||a0+b0+2*d0+(ye?m0:v0)+(yf?m1:v1)>cap)return false;
   return solve(a1,b1,d1,e-(ye?0:1),f-(yf?0:1),t-1)&&solve(a0,b0,d0,e-(ye?1:0),f-(yf?1:0),t-1);
 }
 // zero-only subcube, i ignored
 for(let u=0;u<=a;u++)for(let v=0;v<=b;v++)for(let w=0;w<=d;w++)
  if(test(u,v,w,a-u,b-v,d-w,true,true)){memo.set(key,true);return true;}
 // constrain i=1 or i=0
 for(let u=0;u<=a;u++)for(let w=0;w<=d;w++)
  if(test(u+w,0,0,a-u,b+w,d-w,false,true)){memo.set(key,true);return true;}
 for(let v=0;v<=b;v++)for(let w=0;w<=d;w++)
  if(test(0,v+w,0,a+w,b-v,d-w,true,false)){memo.set(key,true);return true;}
 // force a side coordinate to 1; selects single or pair of clean states, no centers
 if(a&&test(1,0,0,a-1,b,d,false,false)||b&&test(0,1,0,a,b-1,d,false,false)||
  d&&(test(1,0,0,a,b+1,d-1,false,false)||test(0,1,0,a+1,b,d-1,false,false)||test(0,0,1,a,b,d-1,false,false))){memo.set(key,true);return true;}
 memo.set(key,false);return false;
 };return {solve,memo};
}
function verify(r,leaves,bud){
 const first=new Map();
 for(let j=0;j<leaves.length;j++)for(let l=0;l<=leaves[j].length;l++){
 const s=leaves[j].slice(0,l);if(!first.has(s))first.set(s,j);}
 const {solve,memo}=Can(),bad=[];
 for(let i=0;i<=r;i++){
  const w=leaves[i],p=[...w].map((_,l)=>first.get(w.slice(0,l)+"1"));
  const dist=j=>p.reduce((n,x,l)=>n+ (+(j>=x)!==+w[l]),0);
  let a=i<r?r-1-i:0,b=0,d=0;
  for(let j=0;j<r;j++)if(i!==j&&dist(j)===1){if(j>i){d++;a--;}else b++;}
  let e=2-dist(r),f=i<r?1:-1;
  if(!solve(a,b,d,e,f,bud-w.length))bad.push({i,w,a,b,d,e,f,t:bud-w.length});
 }
 return {bad,count:memo.size};
}
function suffix(r,e){
 const b=r+1-e,m=Math.log2(b);
 return Array.from({length:b},(_,i)=>{
 const w=i.toString(2).padStart(m,"0");return i<b-e?[w]:[w+"0",w+"1"];
 }).flat();
}
const result=verify(78,suffix(78,15),13);
if(result.bad.length || result.count!==621)throw Error(JSON.stringify(result));
console.log(result);  // {bad:[],count:621}
```

Thus the cost is at most 78+13=91, and the forced-balance lower bound rules out 90. The separate-verification barrier is bypassed exactly by letting a finishing query jointly distinguish the centers and some of their one-digit alternatives.
