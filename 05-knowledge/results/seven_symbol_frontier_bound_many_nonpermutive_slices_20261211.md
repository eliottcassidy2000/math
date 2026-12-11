# Seven-symbol frontier: every extremizer has at most four bad slices

Continue [the exact one-bad-slice result](seven_symbol_frontier_radius_one_and_single_bad_slice_20261211.md). A common weighted-sorting norm yields a uniform loss even though some nonpermutive seven-symbol matrices have Euclidean operator norm greater than seven. In an arbitrary radius gate with \(M=7^{R-1}\) slices, \(t\) of them nonpermutive, the spectral radius satisfies
\[
 \rho\le 1-\frac{t}{25\cdot 7^R}.
\]
Thus no gate with \(t\ge5\) can attain or beat the one-bad-slice construction. The all-radius optimization on seven symbols reduces to mixtures with two, three, or four bad slices and their permutive companions.

For a nonnegative vector \(x\), put its coordinates in decreasing order and use the norm defined by the sorted weights \((1000,210,53)\). Extend to arbitrary vectors by absolute values. Any permutation-slice count matrix has norm at most seven, since it has all row and column sums seven, so the rearrangement/majorization inequality applies. A nonnegative matrix preserves the positive-vector estimates under this absolute-value extension.

For a bad slice matrix, within each coordinate order cone it suffices to test the three step vectors consisting of one, two, or three initial ones. Indeed any \(x\) in that cone is a nonnegative combination of those vectors and its sorted norm is linear there. The integer replay below verifies the bound \(174/25\) on the ratio for every bad matrix and every step vector. Thus the norm of the average is at most \(((M-t)7+t(174/25))/(7M)\). If \(t\ge5\), its unnormalized deficit is at least \(1/5\), whereas \(2-2\cos(\pi/7)<1/5\).

The numerical weights are not assumed optimal. The point is an explicit common norm that handles mixtures, where maximizing the individual Perron eigenvalues would not justify an upper bound.

```javascript
const wt=(a)=>a.slice().sort((a,b)=>b-a).reduce((s,v,j)=>s+v*[1000,210,53][j],0);
let count=0,types=new Set;
for(let w=0;w<7**6;w++){
 let z=w,g=[0];for(let i=1;i<7;i++){g.push(z%7);z=Math.floor(z/7);}
 if(new Set(g).size===7)continue;
 let A=Array(9).fill(0);for(let a=1;a<=3;a++)for(let i=0;i<7;i++){
  let b=(g[(i+a)%7]-g[i]+7)%7;if(b)A[3*(a-1)+Math.min(b,7-b)-1]++;
 }
 let k=A.join();if(types.has(k))continue;types.add(k);
 for(let S=1;S<8;S++){let v=[S&1,S>>1&1,S>>2&1],q=[0,1,2].map(i=>v.reduce((s,w,j)=>s+w*A[3*i+j],0));
   if(25*wt(q)>174*wt(v))throw Error("norm failure");count++;
 }
}
if(types.size!==4208||count!==29456)throw Error("census");console.log(types.size,count);
```
