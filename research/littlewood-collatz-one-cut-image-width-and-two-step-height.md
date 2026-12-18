# Charge final image widths, not starting widths

For the [one-cut itinerary bank](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md), the sharper bound on the number of real-in-band odd seeds surviving r genuine accelerated steps in I=[a,2a) is

    r+1 + a/(2·3^r)

(strict upper bound), with half the old width coefficient. The real map is injective with one cut, so the r-step pieces have disjoint *final images*, at most r+1 of them. For each piece, subtract the affine formulas for two integer starts. The final difference is divisible by 3^r since division by powers of 2 is invertible modulo 3^r; it is even since both final sites are odd. Hence final images of actual starts lie in a progression of spacing 2·3^r within that piece's image. Charge the image length, not the source length, and sum once. More precisely the width coefficient is the length of the entire r-step real image divided by 2·3^r. In a primitive cycle with n band sites and e exits this yields n<(e+1)r+1+a/(2·3^r).

This is another instance of keeping the named destination of a signed transition rather than replacing it with a common upper bound on source distortion. It combines with the [two-step height census](https://github.com/eliottcassidy2000/math/blob/41c359b877c2c0e5a348fcc6f97975b459d402b1/research/collatz-two-step-height-census-suffix-width.md) without assuming independence. Write B=2k−h and s for the number of sites at least 2m. At least B one-halving images are above 3m/2; at least B−s additional images of words 12 are above 9m/8, disjoint by their final incoming exponent. If B≤s use zero extra discount. Otherwise, after charging s as high sites, the weakest assignment places all s overlaps in the higher of the two groups, so the sum of logarithms gives

    3mD < k−s/2−(4/9)max(0,B−s),  D=h log 2−k log 3.

Using e≤s and r=0,…,89 improves the common minimum for Banthia’s 447 rows from 117,642,787,291,118 to **120,076,177,109,485** with image widths alone, and to **120,593,961,019,184** with the two-step discount. The shortest candidate gives all three minima, the final one at depth 34. These are necessary population bounds, not period exclusions. For fixed r the margin in the weighted test is piecewise linear concave in s and positive at s=k−1, so its positive set is a terminal interval for binary search.

Replay with [the CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) in csv:

```js
const replay = (csv) => {

const S=10n**65n;
function l(d){let lo=0n;for(let j=0n;j<70n;j++)lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));const b=141n*d**139n*(d*d-1n);return [lo,lo+70n+(2n*S+b-1n)/b];}
const [lo2]=l(3n),[,hi3]=l(2n);

let rs=[];
for(const row of csv.trim().split(/\r?\n/).slice(1)){
 const [N,k,h]=row.split(",").map(BigInt);
 if(N>200000000000000000n)continue;
 const D=h*lo2-k*hi3; if(D<=0n)throw Error("precision");
 const B=2n*k-h;
 const solve=mode=>{
  let ans=0n,depth=0n;
  for(let r=0n;r<90n;r++){
   const P=(mode?108n:54n)*D*3n**r;
   const ok=s=>{
    const budget=18n*k-(mode===2?9n*s+8n*(B>s?B-s:0n):0n);
    return P*(k-s-(s+1n)*r-1n)<budget*S;
   };
   let a=ans,b=k-1n;
   while(a<b){const m=(a+b)>>1n;if(ok(m))b=m;else a=m+1n;}
   if(a>ans){if(ok(a-1n)||!ok(a))throw Error("boundary");ans=a;depth=r;}
  }
  return [ans,depth];
 };
 rs.push([N,...[0,1,2].map(solve)]);
}
return [rs.length,[1,2,3].map(i=>rs.reduce((a,b)=>a[i][0]<b[i][0]?a:b)),rs.slice(0,4)];
};
console.log(JSON.stringify(replay(csv), (_,x) =>
 typeof x === "bigint" ? x.toString() : x));
```
