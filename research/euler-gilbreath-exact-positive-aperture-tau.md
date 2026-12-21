# Exact positive-gap two-append criterion: a one-unit boundary correction

The [exact suffix minimum theorem](https://github.com/eliottcassidy2000/math/blob/176ba63d130f83617a0c02bdde8c8f3930c0b87f/research/gilbreath-exact-tau-uniform-two-step-suffix-minimum.md) characterizes when every admitted first input leaves the next edge overload-free. For positive prime half-gaps, an overload that removes only zero is harmless. The exact necessary-and-sufficient condition for **no positive holes after every positive first input** is
```
d_0 <= 2 + tau(d[2:])
d_i <= 1 + tau(d[i+2:])   for i>=1.
```
Assume the old edge is nonempty, d_0>=1, and its aperture is the full interval from zero to 1+sum(d). Here tau is the minimum sum of successive heights including the starting height, as in the linked theorem. No statement about infinite prime renewal.

Proof: For a particular first x, let y be the fresh edge. If its last overloaded index is l, the [highest-hole formula](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md) reads
```
highest hole = sum(y_j,j<l) + (y_l - 1 - sum(y_j,j>l)) - 1.
```
The bracket is a positive integer. If l>=1, then the prefix sum is at least y_0=x>=1, so this is a positive hole. If l=0, it is a positive hole exactly when the bracket is at least two. Thus require overload excess at most one at index zero and at most zero elsewhere. Each bound is sufficient by y_i−y_(i+1)≤d_i and tau for the remaining suffix. It is necessary by the same rising-branch witness x=sum(d_j,j<=i+1)+z, with z minimizing tau: all inequalities at the named driver then become equalities. An overload at a later driver would still yield a positive hole. The last old driver is binary by old no-overload, and the new final height is binary by admission.

For prime 29 the old edge is [3,1,0,0,0,0,0,1]. The first threshold is exactly 2+tau([0,0,0,0,0,1])=3, and the rest pass automatically. This absorbs the former exceptional case into the theorem.

Verified independently against literal folds on all 1,716 full-aperture nonempty edges of length at most six with entries in 0..4 and positive first driver:
```js
function emit(d,x){let a=[x];for(const v of d){x=Math.abs(x-v);a.push(x);}return a;}
function tau(d){let m=Infinity;for(let x=0;x<=d.reduce((s,v)=>s+v,0);x++)m=Math.min(m,emit(d,x).reduce((s,v)=>s+v,0));return m;}
let count=0;
for(let n=1;n<=6;n++)for(let q=0;q<5**n;q++){
 let a=q,d=[];for(let i=0;i<n;i++){d.push(a%5);a=Math.floor(a/5);}
 if(!d[0])continue;
 const C=1+d.reduce((s,v)=>s+v,0);
 if(Array.from({length:C+1},(_,x)=>x).some(x=>emit(d,x).at(-1)>1))continue;
 const pred=d.every((v,i)=>v<=(i===0?2:1)+tau(d.slice(i+2)));
 let exact=true;
 for(let x=1;x<=C;x++){
  const y=emit(d,x),D=1+y.reduce((s,v)=>s+v,0);
  for(let z=1;z<=D;z++)if(emit(y,z).at(-1)>1)exact=false;
 }
 if(pred!==exact)throw Error(JSON.stringify(d));
 count++;
}
if(count!==1716)throw Error("census");
```
