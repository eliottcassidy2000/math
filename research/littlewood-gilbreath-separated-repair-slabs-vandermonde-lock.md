# Fixed repair slabs at large spacing have a Vandermonde lock

Fix finitely many slab shapes and quotas, with starts at a_i D for distinct fixed integer labels a_i. Vary the separation parameter D without growing the slabs. For sufficiently large D, keeping the joint moments exact below degree r forces
```
 sum_i a_i^ell m_(i,j) = 0    for every j+ell < r,
```
where m_(i,j) is the ordinary local residual in slab i against its half-full bank. In particular, with s slabs, the local moments vanish for j≤r−s. The maximum true correction at degree r grows at most like D^min(s−1,r−1).

This explains the [two-slab quartic collapse](https://github.com/eliottcassidy2000/math/blob/96b0a8f7a9683cea8bf1759fef2502680ed36665/research/littlewood-gilbreath-two-slab-half-center-quartic-integrality-collapse.md) and distinguishes it from [results with growing slabs](https://github.com/eliottcassidy2000/math/blob/d83ea161579c47ebc84a5a3670c0f937049484d2/research/gilbreath-two-separated-repair-slabs-sharp-newton-exponent.md). With fixed n=8, two half-full slabs cannot even match grades 0–4 at **any** disjoint spacing. With **three** length-32 slabs, the fifth grade can instead be paid by an exact distinct subset of value **8D²+64D+512** for every D≥32.

## Proof of the lock

The joint residual at degree k has the expansion
```
 P_k(D) = sum_(j=0)^k binom(k,j) D^(k−j) sum_i a_i^(k−j) m_(i,j).
```
Multiply by a fixed common denominator; the coefficient values now lie in a finite integer set as one varies the distinct selections on each fixed slab. For D greater than the maximum absolute coefficient, an integer polynomial vanishing at D has each coefficient zero: reduce modulo D, then divide and repeat. This bound is uniform over the banks and the finitely many k<r. For each j≤r−s the first s equations in ell have an invertible Vandermonde matrix. The surviving powers in P_r have degree at most s−1; the local count quotas also kill j=0, giving the stated bound.

For two length-eight slabs at D≥17, use the [explicit quartic classification](https://github.com/eliottcassidy2000/math/blob/96b0a8f7a9683cea8bf1759fef2502680ed36665/research/littlewood-gilbreath-two-slab-half-center-quartic-integrality-collapse.md): the two opposite length-eight words are the only candidates after grades 0–3, and their grade-four residual is nonzero. The short-spacing check below covers D=8 through 16. The fractional center itself exists at every spacing, by definition.

## Three slabs at grade five

Use centered coordinates on each length-32 slab with global centers −D,0,D. The three sets below each choose 16 distinct slots. Their ordinary local jets in degrees 3,4,5 are respectively (48,−768,69960), (−96,0,−78480), (48,768,69960). All lower local moments vanish. Consequently the degree-three sum and the degree-four sum plus first center interaction vanish. The degree-five residual is 960D²+7680D+61440 in ordinary powers. Since all lower residuals are zero, divide by 5! to obtain the Newton coefficient. The quadratic leading power reaches the Vandermonde upper exponent at three slabs.

```js
const tm=j=> (j.toString(2).split("1").length-1)%2?-1:1;
const plus8=j=>-tm(j%8); // sign + gives local Newton grade three +4
const A=Array.from({length:32},(_,j)=>j<16?plus8(j):tm(j-16));
const B=Array.from({length:32},(_,j)=>j<16?-plus8(j):plus8(31-j));
const C=A.map((_,j)=>-A[31-j]);
const jet=x=>Array.from({length:6},(_,k)=>x.reduce((s,q,j)=>s+q*(j-15.5)**k,0)/2);
const v=[A,B,C].map(jet);
if(String(v)!=="0,0,0,48,-768,69960,0,0,0,-96,0,-78480,0,0,0,48,768,69960")
 throw Error("three-slab witness");
const T=[];
for(let m=0;m<256;m++){
 const A=Array.from({length:8},(_,i)=>i).filter(i=>m>>i&1);
 if(A.length!==4)continue;
 T.push(Array.from({length:5},(_,k)=>Array.from({length:8},(_,j)=>j)
 .reduce((s,j)=>s+(A.includes(j)?1:-1)*j**k,0)/2));
}
const choose=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
for(let D=8;D<=16;D++)for(const a of T)for(const b of T){
 if(choose.every((row,k)=>a[k]+row.reduce((s,q,j)=>s+q*D**(k-j)*b[j],0)===0))
  throw Error("unexpected two-slab bank");
}
```

The [minimum-support Prouhet test](https://github.com/eliottcassidy2000/math/blob/4dfb0df76068e04d23e608d23eff8892480f4012/research/gilbreath-separated-slab-prouhet-minimum-support.md) similarly benefits from balance forcing local equations. The theorem here concerns finite slab shapes and the power of the separation scale, not prime-gap signs.
