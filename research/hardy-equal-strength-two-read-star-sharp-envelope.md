# The equal-strength two-read gap on arbitrary binary stars

[Hadamard's three-leaf example](https://github.com/eliottcassidy2000/math/blob/57eca9fd37250c1378f83a2cc0f34dd1846ad747/research/hadamard-broadcast-two-read-asymmetric-star-equal-single-strength.md) is sharp among *all* finite equal-strength binary stars, not only the symmetric three-channel family. Assume a fair binary root, independent leaves conditional on the root, and distinct leaf reads. If each leaf alone has Bayes accuracy r, the two-read feedback gain is at most (2r−1)(1−r)/2, hence at most 1/16. For 1/2<r<1, equality in the bound at fixed r occurs exactly when, after gauging the outputs, the offsets are −(1−r), +(1−r), each once, and all other offsets zero with at least one zero.

## Proof and exact formula

Gauge each output so plus favors root plus. The leaf probabilities of plus under root plus and minus are r+x and 1−r+x, respectively. Then |x|≤c=1−r. Set d=2r−1. For two leaves of offsets x,y the root-conditional probability difference is −d(x+y) at each disagreement, with agreement-plus favoring root plus and agreement-minus favoring root minus. Thus the optimal fixed pair has success r + d M/2, where M=max over distinct leaves of |x+y|.

Starting with offset x, let U,L be the maximum and minimum offsets of other leaves. Starting from the rule “guess the first sign,” the two branches improve its accuracy by d(x+U)_+/2 and d(−x−L)_+/2. This gives the exact adaptive score by maximizing their sum over the first leaf (for fewer than two leaves there is no gain). If at most one branch improves, its score is already attained by a fixed pair. Otherwise the adaptive gain over guessing the first sign is d(U−L)/2. But M≥max(|x+U|,|x+L|)≥(U−L)/2. Thus the feedback advantage is at most d(U−L)/4≤dc/2. Equality requires U=c and L=−c and M=c. The two pair sums involving x then force x=0. Pairing any additional nonzero offset with the extremum of its sign would make M>c, so all others are zero. Conversely that multiset attains the bound. Maximizing dc/2 in r gives precisely 1/16 at r=3/4.

[Cauchy's reflected family](https://github.com/eliottcassidy2000/math/blob/6d226aa314d2c752885169d2ef37c149d03fe94c/research/cauchy-broadcast-asymmetric-two-read-feedback.md) can exceed 1/16 because the individual strengths there are not all equal. The separate [parity-seam board](https://github.com/eliottcassidy2000/math/blob/f378832393f88023a9f5d40cff2873dcbd28d9d4/research/hardy-three-read-feedback-pairwise-shadow.md) needs three reads and uses dependence, not independent star channels.

## Integer-grid replay

For r=R/16 on each interior grid strength, check all ordered four-leaf offset boards. The following code independently evaluates raw likelihoods; divide the recorded scores by 512 to obtain probabilities.

```js
for(let R=9;R<16;R++){
 const c=16-R,d=2*R-16;
 const leaf=x=>[16-R+x,R+x];
 function branch(x,y,a){
   const X=leaf(x),Y=leaf(y);
   return [0,1].reduce((s,b)=>s+Math.max(...[0,1].map(i=>
       (a?X[i]:16-X[i])*(b?Y[i]:16-Y[i]))),0);
 }
 for(let w=-c;w<=c;w++)for(let x=w;x<=c;x++)
 for(let y=x;y<=c;y++)for(let z=y;z<=c;z++){
  const xs=[w,x,y,z];let A=0,F=0;
  xs.forEach((u,i)=>{
   const vs=xs.filter((_,j)=>i!==j);
   for(const v of vs)F=Math.max(F,branch(u,v,0)+branch(u,v,1));
   A=Math.max(A,Math.max(...vs.map(v=>branch(u,v,0)))+Math.max(...vs.map(v=>branch(u,v,1))));
  });
  if(A-F>d*c || ((A-F===d*c)!==(w===-c && x===0 && y===0 && z===c))) throw Error(xs);
 }
}
```
