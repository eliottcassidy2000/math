# Fourth through sixth moments still permit prime aliases at sharp width ten

The [third-moment all-prime width-ten example](https://github.com/eliottcassidy2000/math/blob/0fcf5dbceada843e55d00fee972a0ddf982fe734/research/weil-gilbreath-third-moment-width-ten-prime-2-alias.md) and the [integer all-order parity threshold](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) predict three more orders at the same width before the next dyadic jump. These are explicit all-prime realizations at **orders four, five, and six**. In all cases the first two entries and final entry are pinned across the pair, every parity and comparison sign (including ties) agrees, and the two apices are 1 and 3. The rows skip primes.

For each pair, its direction v below also gives a family a+30030tv and b+30030tv, t≥0 integral, preserving the signed data, moments within the pair, and both apices. The varying prime forms are admissible. Infinitely many prime instances on each ray would follow from Dickson. The instances at t=0 are certified directly.

```
m=4, apex(a),apex(b)=3,1
a  2 3 5 7 17 367 641 1291 1607 2203
b  2 3 5 7 19 359 653 1283 1609 2203
v  0 0 0 0 10 360 634 1284 1600 2196

m=5, apex(a),apex(b)=1,3
a  2 3 5 107 743 809 1831 1987 2269 2273
b  2 3 5 109 733 829 1811 1997 2267 2273
v  0 0 0 102 738 804 1826 1982 2264 2264

m=6, apex(a),apex(b)=3,1
a  2 3 41 359 401 1277 1451 1801 1949 2557
b  2 3 43 347 431 1237 1481 1789 1951 2557
v  0 0 38 356 398 1274 1448 1798 1946 2550
```

## Why the width and the rays work

Index the gaps from 0 and take moments 0 through m, so order 0 is the span. The top difference divided by two has polynomial X^(8−m)(1−X)^m. With pinned endpoints, the gap difference is (1−X)/X times the top difference polynomial. Its root at 1 has multiplicity m+1, so powers through m annihilate the gap change. Adding the same direction to both rows leaves this difference unchanged. Even increments preserve top parities, and then all parities below.

The integer parity obstruction applies verbatim: for fixed first two entries, final entry and these moments, a width-n difference divided by two is a combination of X^j(1−X)^m, 2≤j≤n−2−m. On a common sign sheet, the apex coefficient reduces to the binomial row mod 2. A basis stencil evaluates to binom(n−1+m,j+m) mod 2. The only nonempty cases below width ten are m=4 at width 8 or 9 and m=5 at width 9. The corresponding lists are {binom(11,6)}, {binom(12,6),binom(12,7)}, {binom(13,7)}; all are even. Thus opposite apices 1 and 3 require width at least ten regardless of primality.

For the rays, every signed difference of v is weakly on the correct side in the common sign sheet; at a comparison tied in the original pair, the derivative is zero. The signed apex of v is zero. Applying the signs row by row therefore proves the claim for all t, not just those sampled. This extends the [admissible third-order ray technique](https://github.com/eliottcassidy2000/math/blob/449ca768006a91632eecf640adbf0271c10faa56/research/gilbreath-third-gap-moment-sharp-width-ten-all-prime-alias.md). For t=0 primality follows by trial division. For t varying, the nonconstant forms number 11, 13 and 15. For primes p≤15, 30030 is divisible by p and all varying intercepts are primes >15. For p>15 the number of forms is smaller than p, and no form is identically zero mod p: its intercept is prime and does not divide its slope. The latter check and the directional sign test are included below.

## Exact verifier
```js
const rows=[{"m":4,"a":[2,3,5,7,17,367,641,1291,1607,2203],"b":[2,3,5,7,19,359,653,1283,1609,2203],"v":[0,0,0,0,10,360,634,1284,1600,2196],"apex":[3,1]},{"m":5,"a":[2,3,5,107,743,809,1831,1987,2269,2273],"b":[2,3,5,109,733,829,1811,1997,2267,2273],"v":[0,0,0,102,738,804,1826,1982,2264,2264],"apex":[1,3]},{"m":6,"a":[2,3,41,359,401,1277,1451,1801,1949,2557],"b":[2,3,43,347,431,1237,1481,1789,1951,2557],"v":[0,0,38,356,398,1274,1448,1798,1946,2550],"apex":[3,1]}];
const assert=x=>{if(!x)throw Error("certificate failed");};
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const diff=a=>a.slice(1).map((x,i)=>x-a[i]);
const triangle=a=>{
 const signs=[];while(a.length>1){let d=diff(a);signs.push(d.map(Math.sign));a=d.map(Math.abs);}
 return {signs,apex:a[0]};
};
const moments=(a,m)=>Array.from({length:m+1},(_,k)=>diff(a).reduce((s,x,i)=>s+BigInt(i)**BigInt(k)*BigInt(x),0n)).join(",");
for(const {m,a,b,v,apex} of rows){
 assert([...a,...b].every(prime));
 assert([a,b].every(x=>diff(x).every(d=>d>0)));
 assert(a.every((x,i)=>(x-b[i])%2===0)&&a[9]===b[9]);
 assert(moments(a,m)===moments(b,m));
 const A=triangle(a),B=triangle(b);
 assert(JSON.stringify(A.signs)===JSON.stringify(B.signs));
 assert(A.apex===apex[0]&&B.apex===apex[1]);
 let w=v;
 for(const s of A.signs){
  let d=diff(w);
  assert(d.every((x,i)=>s[i]===0?x===0:x*s[i]>=0));
  w=d.map((x,i)=>x*s[i]);
 }
 assert(w[0]===0);
 for(let i=0;i<v.length;i++)if(v[i]){
  assert(v[i]>0);for(const x of [a[i],b[i]])assert(x>15 && (30030*v[i])%x!==0);
 }
}
```

A useful search strategy is to choose the two rows up to their last entry, keep only compatible comparison sheets there, and work backward from apex 1 or 3 using the signed preimages under each rightmost fold. This produces a finite menu for the common terminal instead of guessing one. The results show that retaining several moments still does not substitute for consecutiveness; they do not contradict Gilbreath's conjecture.
