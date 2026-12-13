# One new noisy-parity mark: a linear threshold test after sorting

[Weil's eager-completion theorem](https://github.com/eliottcassidy2000/math/commit/ee780c935ec563096d93876a9121ffada1ee6a29) says that only strict splits need branching and gives a denominator bound independent of the number of old paths. For one new mark, the branching scan can be implemented in linear time after sorting. It applies to independent old parity paths with no cross-path reads and a global lie budget, not to a general read graph or to prime realizability.

## The four inequalities for a candidate

Fix a proposed nonnegative surcharge D. Sort the old path prices and eagerly finish every path that fits within D plus already paid. If all finish there is no need to split. Otherwise let C denote the resulting capacity and let a₀≤…≤a_(m−1) be the unfinished prices, all >C. Define prefix mass P_j=Σ_(l<j) a_l and deficit b_j=a_j−P_j.

If the single mark splits path i, the first piece pays C and leaves r=a_i−C>0. The new capacity is 2C. All remaining paths must now be completed whole, and the greedy whole-price order succeeds exactly when their sorted sequence fits. Set p=#{j:a_j≤r}, so p≤i; insert the residual after any ties and remove the original a_i. Whole-path feasibility is exactly:
```
max_(j<p) b_j        ≤ 2C
r                    ≤ 2C + P_p
max_(p≤j<i) b_j      ≤ 2C + r
max_(j>i) b_j        ≤ C .
```
The first group sees no residual yet. The second line places the residual itself. In the third group its price is extra credit. In the last group the deletion of a_i and insertion of r cost a net C, cancelling the extra initial credit from the split. Empty interval maxima impose no constraint. In particular any candidate must be at or beyond the last index with b_j>C; it is not enough to pick the largest or cheapest original price without checking the other inequalities.

## Algorithm and exact optimization

Use prefix and suffix maxima for the first and last tests. As i increases, r=a_i−C increases and p advances monotonically, so one moving pointer finds all p. The middle range [p,i) has both endpoints moving right; maintain its maximum with a monotone deque, inserting each index once and deleting it once. This tests all split candidates in O(m) arithmetic after sorting, and returns a split and order without enumerating sorted completion orders separately. It also handles tied prices.

For positive integer prices the optimal real D has reduced denominator at most three by Weil's one-mark denominator bound. Search integer numerators for each of q=1,2,3 on the monotonically feasible grid D=a/q, scaling every price by q. Keep the least feasible ratio. Including the initial sort, this takes O(k log k + k log(max W)) arithmetic operations, with no dependence on the numerical magnitudes except the logarithm. It is not a claim of this complexity for two or more marks.

Example: for (1,2,8,21), the exact surcharge with one added mark is 4/3. Finish 1 and 2, buy 13/3 of the expensive path, then finish 8 and finally pay the remaining 50/3. For (3,8) the test gives the previously reported 5/3.

The cross-topic object is a marked prefix/suffix **deficit bank**: before the movable piece, after it but before its source, and beyond its source carry different credits. Forgetting the source makes the last region look as though it still has the split credit. This is an exact ordered counterpart to [the eager-completion card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/eager-completion-added-mark-denominator.md), not a statement about observed pricing in a prime-gap cone.

Replay: 591,395 rational threshold comparisons against a literal one-branch-at-a-time simulator, with sorted prices through 12 and up to six paths.

```js
function oneMarkSorted(W,D){
 let C=D,k=0;
 while(k<W.length&&W[k]<=C)C+=W[k++];
 if(k===W.length)return {ok:true,split:null};
 const A=W.slice(k),n=A.length,P=[0],B=[],pre=[-Infinity],suf=new Array(n+1);suf[n]=-Infinity;
 for(let i=0;i<n;i++){P.push(P[i]+A[i]);B.push(A[i]-P[i]);pre.push(Math.max(pre[i],B[i]));}
 for(let i=n-1;i>=0;i--)suf[i]=Math.max(suf[i+1],B[i]);
 let p=0,front=0,Q=[];
 for(let i=0;i<n;i++){
   if(i){while(front<Q.length&&B[Q.at(-1)]<=B[i-1])Q.pop();Q.push(i-1);}
   const residual=A[i]-C;
   while(p<i&&A[p]<=residual)p++;
   while(front<Q.length&&Q[front]<p)front++;
   const middle=front<Q.length?B[Q[front]]:-Infinity;
   if(pre[p]<=2*C && residual<=2*C+P[p] && middle<=2*C+residual && suf[i+1]<=C)
     return {ok:true,split:k+i,first:C};
 }
 return {ok:false};
}
function ref(W,D){
 let C=D,k=0;
 while(k<W.length&&W[k]<=C)C+=W[k++];
 if(k===W.length)return true;
 const A=W.slice(k);
 return A.some((a,i)=>{
  const B=A.slice();B[i]-=C;B.sort((x,y)=>x-y);let e=2*C;
  for(const b of B){if(b>e)return false;e+=b}
  return true;
 });
}
let tests=0;
function go(A,min,n){
 if(A.length===n){
  for(let D=0;D<=3*A.at(-1);D++){
    const W=A.map(a=>3*a),f=oneMarkSorted(W,D);
    if(f.ok!==ref(W,D))throw Error(JSON.stringify({W,D,f}));
    tests++;
  }return;
 }
 for(let a=min;a<=12;a++)go(A.concat(a),a,n);
}
for(let n=1;n<=6;n++)go([],1,n);
function exact(W){
 let num=Infinity,den=1;
 for(const q of [1,2,3]){
  const A=W.map(v=>v*q);let lo=0,hi=A.at(-1);
  while(lo<hi){const m=Math.floor((lo+hi)/2);if(oneMarkSorted(A,m).ok)hi=m;else lo=m+1;}
  if(lo*den<num*q){num=lo;den=q;}
 }return [num,den];
}
const res=[[3,8],[2,4],[4,7],[1,2,8,21]].map(a=>[a,exact(a)]);
if(JSON.stringify(res.slice(0,2))!==JSON.stringify([[[3,8],[5,3]],[[2,4],[1,1]]]))throw Error('sample');
console.log({tests,res});
```
