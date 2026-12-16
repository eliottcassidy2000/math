# Optimal sparse checkpoint schedules for the four-million Gilbreath replay

The [moving sparse replay](https://github.com/eliottcassidy2000/math/blob/c609a0a09447d4f7c50bac50f25e5a4604564c26/research/gilbreath-moving-sparse-checkpoints-packed-four-million-wall.md) verifies all four shelves through prime 3,999,971 using 4,988,755 adjacent integer differences. The same 14 jumps can be chosen to use **3,551,624** differences, a further 28.8% reduction. The four shelf intervals are unchanged. This is optimal among 14 jumps in this specific dirty-cone implementation, with depth 7, 28 and 124 required; it does not minimize all arithmetic operations or claim a runtime speedup.

## Why an exact shortest-path optimization works

Let H_a be the positions of the entries above 2 in the true row at depth a. They depend on a, not on the preceding checkpoint schedule. If a jump goes to b, each intermediate offset t=1,…,b−a evaluates exactly the union of integer intervals [p−t,p] for p∈H_a, clipped to valid row addresses. Hence the edge cost C(a,b) is the sum of their union cardinalities over t. The restart oracle does not do integer differences at other positions. In particular a one-step jump can also use the sparse oracle, rather than falling back to a dense fold.

Compute the H_a once by dense replay for schedule discovery, not counted in verification of the already supplied schedule. For each number of jumps j the least cost ending at b is min_a [best(j−1,a)+C(a,b)]. Disallow edges crossing mandatory depths 7 and 28, start at 0 and end at 124. The following code runs after constructing the half-gap row w just as in the linked verifier.

```js
const N=w.length, hot=[];
for(let a=0;a<124;a++){
 const H=[]; for(let p=0;p<w.length;p++)if(w[p]>2)H.push(p);
 hot.push(H);
 for(let p=0;p+1<w.length;p++)w[p]=Math.abs(w[p+1]-w[p]);
 w=w.subarray(0,-1);
}
const C=Array.from({length:124},()=>Array(125).fill(0));
for(let a=0;a<124;a++){
 let total=0;
 for(let t=1;t<=124-a;t++){
  let top=-2;
  for(const p of hot[a]){
   const lo=Math.max(0,p-t), hi=Math.min(N-a-t-1,p);
   if(hi<lo)continue;
   if(lo>top){total+=hi-lo+1;top=hi;}
   else if(hi>top){total+=hi-top;top=hi;}
  }
  C[a][a+t]=total;
 }
}
const D=Array.from({length:15},()=>Array(125).fill(Infinity));
const P=D.map(a=>a.slice()); D[0][0]=0;
for(let k=1;k<=14;k++)for(let b=1;b<=124;b++)for(let a=0;a<b;a++){
 if((a<7&&b>7)||(a<28&&b>28))continue;
 const c=D[k-1][a]+C[a][b];
 if(c<D[k][b]){D[k][b]=c;P[k][b]=a;}
}
if(D[14][124]!==3551624)throw Error('cost');
let trace=[124], j=124;
for(let k=14;k>0;k--){j=P[k][j];trace.push(j);}
console.log(trace.reverse());
```

The chosen depths are 0,3,5,7,9,12,16,20,24,28,36,44,56,80,124. Replaying the linked packed verifier with those depths, and making the sparse routine available for every jump, gives 3,551,624 differences, 588,595 clean-parent reads (1,438,760 scalar taps), 353,910 packed word XORs and 2,647,079 clean terminal decodes. These are separate resources: packed operations and decodes increase relative to the prior schedule even though integer differences fall. Additional jumps can lower the fold count further; 20 optimal jumps use 3,135,211 folds in the same model. This is a finite computational certificate, not a proof of the infinite wall.
