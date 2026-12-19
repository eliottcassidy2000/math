# Rule 126 crossing-to-panel transport: a tight all-scale bottleneck bracket

[Hadamard's prefix theorem](https://github.com/eliottcassidy2000/math/blob/e01249a73d2ca8c728b3c600f6b7f35682c365c0/research/hadamard-rule126-optimal-column-distance-and-stochastic-order.md) gives a right-moving monotone transport and its minimum total distance. The maximum distance of an individual transported triple is a different objective. Let B_k be the least possible maximum column displacement over all bijections at width 2^k (the bottleneck, or W∞ distance). Then

    B_k ≤ 9145·2^(k−16)                     (k≥16),
    B_k ≥ 73159·2^(k−19)+1                  (k≥19).

Thus at *every* width k≥19 the normalized bottleneck lies in an interval of length less than 1/524288, between about 13.9540% and 13.9542% of a panel. At width 2^19 it is exactly 73160. This is different from the mean minimum movement of about 4.02%. The bounds do not assert that the upper dyadic fraction is an exact asymptotic limit.

## Sorted matching and a prefix test

On a line, crossing pairs may be uncrossed without increasing the maximum distance, so the equally ranked pairing minimizes the bottleneck. Since the source is stochastically to the left, its sorted pairing never moves left. Thus B_k≤d iff for every column x the number of source triples in columns ≤x is at most the number of target triples in columns ≤x+d.

Use Hadamard's 17-state carry transfer, with two nonnegative operators T_0,T_1 on terminal column vectors (processing the high prefix first for this calculation) and T=T_0+T_1. For the upper bound decompose both compared columns x and x+d into high 16-bit prefixes p and p+9145 and the **same** low suffix. For each such pair of high prefixes let v be the target-minus-source vector of all strictly earlier prefixes, and w be the target-minus-source vector of the named prefix itself. When refining the shared suffix by bit b, the two vectors become

    b=0: (T v, T_0 w),
    b=1: (T v + T_0 w, T_1 w).

At no remaining bits the desired inequality is the initial-state coordinate of v+w. One can stop an entire branch as soon as v and v+w are both componentwise nonnegative: either refinement preserves those two inequalities by nonnegativity of the transfer matrices. There are initially only 28 unresolved high prefixes. At six additional binary levels they all enter this cone. Any comparison beyond the right edge of the target panel is automatic.

For the lower bound use exclusive prefixes at width 2^19: source prefix ending just before 224988 has strictly more mass than target prefix ending just before 298147. When both boundaries scale by 2^r the same comparison is the initial-state coordinate of T^r applied to their difference vector. It is negative for r=0,…,6. At six the entire vector is nonpositive, and its strictly negative support is invariant under the support map of T. Hence the comparison stays strictly negative for every r. The last included source column must send some mass at least as far as the first excluded target column, proving the lower bound with its +1.

## Finite certificate

The following embeds the transitions and the two terminal columns from the same signed carry certificate. All transfer arithmetic is integer.

~~~js
const E=[[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,9],[0,10],[1,11],[1,12]],[[0,4],[1,5]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,13],[0,14],[1,15],[1,16]],[[0,1],[1,8]],[[0,9],[1,12]],[[0,10],[1,11]],[[0,1],[0,3],[1,6],[1,8]],[[0,1],[0,3],[1,6],[1,8]],[[0,2],[0,4],[1,5],[1,7]],[[0,2],[0,4],[1,5],[1,7]],[[0,14],[1,15]],[[0,13],[1,16]]], C=[1,1,0,0,0,1,0,1,0,0,0,0,0,1,1,1,0].map(BigInt), P=[1,1,0,0,0,1,0,0,1,0,0,1,1,0,0,0,0].map(BigInt);
const T=(V,b)=>E.map(row=>row.reduce((s,[x,j])=>s+(b===undefined||b===x?V[j]:0n),0n));
const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),zero=C.map(()=>0n);
function cols(k,V){const A=[];function go(l,v){if(!l){A.push(v);return;}go(l-1,T(v,0));go(l-1,T(v,1));}go(k,V);return A;}
function prefix(k,V,x){
 let w=zero;
 for(let i=k-1;i>=0;i--){
  const b=(x>>i)&1;
  w=b?add(T(w),T(V,0)):T(w);V=T(V,b);
 }
 return w;
}
const A=cols(16,C),B=cols(16,P),d=9145;
const good=(v,w)=>v.every((x,i)=>x>=0n&&x+w[i]>=0n);
let a=zero,b=B.slice(0,d).reduce(add,zero), L=[];
for(let p=0;p<A.length-d;p++){
 const v=sub(b,a),w=sub(B[p+d],A[p]);
 if(!good(v,w))L.push([v,w]);a=add(a,A[p]);b=add(b,B[p+d]);
}
const count=[];
for(let k=0;k<=6;k++){
 count.push(L.length);
 if(L.some(([v,w])=>v[0]+w[0]<0n))throw Error("bad finite upper comparison");
 const Z=[];for(const [v,w] of L){
  const a=T(v),b=T(w,0);
  for(const [x,y] of [[a,b],[add(a,b),T(w,1)]])if(!good(x,y))Z.push([x,y]);
 }L=Z;
}
if(count.join()!=="28,30,13,10,14,14,8"||L.length)throw Error("upper cone did not close");
let v=sub(prefix(19,P,298147),prefix(19,C,224988));
for(let r=0;r<6;r++){if(v[0]>=0n)throw Error("lower prefix");v=T(v);}
const s=v.map(x=>x<0n);
if(v[0]!==-62622379n||v.some(x=>x>0n)||
  E.some((row,i)=>row.some(([b,j])=>s[j])!==s[i]))
 throw Error("lower sign not invariant");
~~~

This is physical-column bottleneck transport on the public Rule 126 orbit. No column permutation without cost is allowed, and no Rule 30 result is asserted.
