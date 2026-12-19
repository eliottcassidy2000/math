# The ten-column frame has 576 optimal histories and two cheapest locked extensions

[Euler's ten-column global optimum](./absolute-shtuka-projective-prefix-exact-ten-global-product.md) is one equivalence class. Inside its normalized representative take a history to mean a full ordering of its ten directions such that **every prefix** is an unrestricted product optimum of that size. There are exactly **576** labelled histories, or **288** up to the frame's projective unimodular symmetry. Every optimal subframe in this ten-column frame extends to such a ten-column history. In the same representative, the cheapest next locked column is either (1,−3) or (1,4), related by that symmetry. Each multiplies the ten-column product by **226,800**. This last calculation does not assert the unrestricted eleven-column optimum.

## Exact prefix state graph

For sizes 0,1,...,10, the numbers of optimal subframes in the fixed winner are
```
1, 10, 17, 8, 7, 9, 3, 8, 2, 2, 1.
```
Use the product minima as independent exact tests, not the cost of deleting just one favored column. On the upward inclusion graph, fill the number of paths to the full frame in descending order of size. The empty-set path count is 576 and no optimal subframe has zero paths to the top. Each read of a first column has a unique interpretation because original direction names are kept. The PGL₂(ℤ) stabilizer consists of the identity and (x,y)↦(x,x−y), as verified by the images of the ambient unit basis. It acts freely on full labelled histories: fixing one would fix each named direction, forcing a projective transformation fixing at least three distinct points to be the identity. Hence exactly 288 orbits.

## Locked extension bounds

Apply the [nearest-slope product bound](./absolute-shtuka-projective-exact-nine-to-ten-marked-extension.md) to the nine nonvertical directions of the ten-column frame. For new primitive (x,y) choose x>0; the vertical determinant supplies x. With the old slope closest to y/x exempted, the other eight slope differences are at least half their differences from the exempt slope. Among the nine choices the smallest product of those eight linear factors at the exempt slope is 225/16. The remaining factor is a nonzero integer. Thus the incident product is at least (225/4096)x^9, greater than 226,800 for x≥6. Since the old finite slopes lie in [−2,3], all nine nonvertical factors are at least four if y≤−2x−4 or y≥3x+4, also giving a larger product. It remains to check 1≤x≤5 and −2x−3≤y≤3x+3. The two named vectors are the only ones attaining the minimum in this finite region.

```js
const A=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3]];
const M=[1n,1n,1n,1n,2n,12n,216n,25920n,9331200n,39191040000n,790091366400000n];
const prod=A=>A.reduce((p,[a,b],i)=>p*A.slice(0,i).reduce((q,[c,d])=>q*BigInt(Math.abs(a*d-b*c)),1n),1n);
const pc=x=>x.toString(2).replace(/0/g,"").length;
const G=[];for(let m=0;m<1024;m++)if(prod(A.filter((_,i)=>m>>i&1))===M[pc(m)])G.push(m);
if(Array.from({length:11},(_,j)=>G.filter(m=>pc(m)===j).length).join()!=="1,10,17,8,7,9,3,8,2,2,1")throw G;
const S=new Set(G),dp=new Map([[1023,1]]);
for(const m of G.slice().sort((a,b)=>pc(b)-pc(a))){
 if(m===1023)continue;
 const sum=Array.from({length:10},(_,i)=>m|(1<<i)).filter(x=>x!==m&&S.has(x)).reduce((s,z)=>s+dp.get(z),0);
 if(!sum)throw m;dp.set(m,sum);
}
if(dp.get(0)!==576)throw dp;
const norm=(x,y)=>x<0||x===0&&y<0?[-x,-y].join():[x,y].join();
const K=new Set(A.map(([x,y])=>norm(x,y))), aut=[];
for(const [a,b] of A)for(const [c,d] of A)if(Math.abs(a*d-b*c)===1)for(const e of [-1,1]){
 if(A.every(([x,y])=>K.has(norm(a*x+e*c*y,b*x+e*d*y))))aut.push([a,e*c,b,e*d]);
}
if(JSON.stringify(aut)!=="[[1,0,0,1],[1,0,1,-1]]")throw aut;
const F=A.filter(([x])=>x), gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), winners=[];
for(const [a,b] of F){
 const P=F.reduce((s,[c,d])=>a===c&&b===d?s:s*Math.abs(c*b-d*a),1);
 if(16*P<225*a**8)throw [a,b,P];
}
if(225*6**9<=226800*4096)throw "slope bound";
for(let x=1;x<=5;x++)for(let y=-2*x-3;y<=3*x+3;y++){
 const P=A.reduce((s,[a,b])=>s*Math.abs(a*y-b*x),1);
 if(gcd(x,y)===1&&P&&P<=226800)winners.push([x,y,P]);
}
if(JSON.stringify(winners)!=="[[1,-3,226800],[1,4,226800]]")throw winners;
```

The [finite prime bank upgrade](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) is the comparable question of whether a prior optimum can continue, rather than just how many final optima exist. The [quotient chain moments](./absolute-shtuka-affine-repair-entire-quotient-flag-moments.md) distinguish a diagram from its stage counts, while the [projective height chart](./absolute-shtuka-projective-global-product-hnf-certificate.md) supplies a separate unrestricted-search mechanism when no prefix is fixed. These are finite determinant and order counts, not a global arithmetic height theorem.
