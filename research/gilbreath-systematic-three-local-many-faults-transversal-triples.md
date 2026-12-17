# Sharp three-local error budgets from transversal triples

This extends the [one-error-plus-erasure systematic budget](https://github.com/eliottcassidy2000/math/blob/805e23d8760ae0f9e916b9b79b941ae34102bf4b/research/gilbreath-systematic-error-erasure-incidence-sharp-regimes.md) and complements the [four-local distance-five bank](https://github.com/eliottcassidy2000/math/blob/6a372b1dc99570fdd1227ba29632a31c061c6ec4/research/systematic-four-local-cyclic-bank-distance-five.md). Keep every named direct read, and allow additional XORs of at most three flags. At distance k+1 each flag must occur in at least k added XORs, by changing only that flag. Thus m+ceil(km/3) reads are necessary.

Write m=3q and label three shores A_i,B_i,C_i over Z/q. Use the triples

    { A_i, B_(i+t), C_(i+2t) }, i∈Z/q, 0≤t<k.

Assume k≤q for odd q, or k≤q/2 for even q. Every flag occurs k times. Every pair occurs at most once: across shores the differences are t, 2t or t, with all eligible t and 2t distinct. More generally over F_q for any prime power q>2 one may take any k≤q slopes and replace 2 by a scalar distinct from 0,1. This gives the same no-repeated-pair condition.

For an input difference supported on s flags, let o be the number of odd triples. A triple meeting the support in j points contributes j−(j mod 2)≤2 binom(j,2) to the loss from the raw ks incidences. Because no flag pair repeats, o≥ks−s(s−1). For 1≤s≤k the total output weight is at least s(k+2−s)≥k+1. For s>k the direct reads already give weight at least k+1. Singletons attain k+1, so the distance and the read budget are both exact. This is an incidence construction: the three shores can carry arbitrary names, with no use of primality rules.

At the current 24-candidate menu, take q=8,k=4 with the displayed **cyclic** construction. The exact systematic three-local cost for two wrong replies (or one wrong reply plus two flagged erasures) is **56 reads**: 24 direct and 32 triples. At k=5 the F_8 version gives 64 reads to correct two wrong replies plus one erasure. These lower bounds remain valid for full classification on the menu, rather than full message recovery: its 441 passing assignments have odd cardinality, so any nonzero input difference separates a passing from a failing assignment somewhere. The claim is not about locating tolls in the prime tape, and it does not move the arithmetic endpoint.

```js
let tests=0;for(const [q,k] of [[3,3],[5,5],[8,4]]){
 const rows=[];for(let t=0;t<k;t++)for(let i=0;i<q;i++)rows.push((1n<<BigInt(i))|(1n<<BigInt(q+(i+t)%q))|(1n<<BigInt(2*q+(i+2*t)%q)));
 for(let i=0;i<3*q;i++)if(rows.filter(x=>x>>BigInt(i)&1n).length!==k)throw Error("degree");
 function test(i,s,w){if(s){let z=s;for(const x of rows){let a=x&w,b=0;while(a){b^=1;a&=a-1n;}z+=b;}if(z<k+1)throw Error("distance");tests++;}if(s<k)for(;i<3*q;i++)test(i+1,s+1,w|(1n<<BigInt(i)));}
 test(0,0,0n);
}console.log(tests);
```

The direct replay checks 18,022 small-support differences; above k the direct reads certify distance without enumeration.
