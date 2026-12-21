# Exactly which minimum omission-order banks need a base report

Use the [complete classification of optimal order banks](https://github.com/eliottcassidy2000/math/blob/50dbdc577c3bd2d8c1f7d9c73fbf5cc0e4d99e3b/research/littlewood-gilbreath-all-minimum-omission-order-banks.md), independently obtained in [Cauchy's proof](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md). Let D be the leading power of two in N and r=N−D.

* If N is even, no optimal bank needs a base report.
* If N is odd, let m be the selected order in the **top** bit sector. An optimal bank needs exactly one base report if and only if **N−m is a power of two**.

Consequently at odd non-Mersenne widths, the number of optimal banks needing one base report is the product of the lower-sector choice counts times the number of powers of two in **[D−r,D−1]**. At Mersenne widths use **[1,D]**, recovering the known special criterion. For example N=55 has 483 optimal banks, with 21 needing a base and 462 needing none. The 21 choose m=39 in the top sector (N−m=16), with their lower choices free.

## Proof

A full bank needs at most one base, and only to repair the center at odd N, by the [reflection quotient](https://github.com/eliottcassidy2000/math/blob/8fb1c9cdbc3107f80f27b1ce668c96e388d8f08a/research/littlewood-gilbreath-full-order-bank-middle-seam.md). Write N=2b+1. A lower-sector order has m≤r. At the center i=b<D, the allowed submask s≤b must satisfy s≤r−m from the low D-residue of S=N−m. This contradicts s≥b−m+1 because b≥r. Thus lower orders cannot supply the central *edge*.

For top orders m<b the center is enabled by the adjacent strip proof, and S is not a power of two: S is less than D but greater than b+1≥D/2. For m≥b, the submask interval at b is exactly [1,S−1], with S=N−m (at m=b its upper endpoint is b=S−1; above b it is 2b−m=S−1). It contains a submask precisely when S is not a power of two. The [middle crossing formula](https://github.com/eliottcassidy2000/math/blob/8fb1c9cdbc3107f80f27b1ce668c96e388d8f08a/research/littlewood-gilbreath-full-order-bank-middle-seam.md) guarantees a base when needed. This gives the criterion, and counting choices in the top interval gives the product.

The selector check below independently tests the center criterion at every optimal top order for 4,094 odd widths.
```js

function check(N,m,i){const S=N-m;let lo=Math.max(0,i-m+1,2*i+2-N),hi=Math.min(S,i,2*i-m);if(lo>hi)return false;let s=0;for(let b=2**Math.floor(Math.log2(S));b>=1;b/=2)if((S&b)&&s+b<=hi)s+=b;return s>=lo;}
function rows(N){
 let R=N,A=[];
 while(R>=2){let D=2**Math.floor(Math.log2(R)),r=R-D;A.push({R,D,r,m:r+1,i:Math.max(1,(R-1)>>1)});R=r;}
 return A;
}
function bit(N,m,i){
 const a=i-Math.max(0,m-i),b=N-i-Math.max(0,Math.min(m,i-1));
 return Number(a>=0&&b>=0&&!(a&b));
}

let n=0;
for(let N=5;N<=8191;N+=2){
 const {D,r}=rows(N)[0],b=(N-1)>>1,lo=r===b?r:r+1,hi=2*r;
 for(let m=lo;m<=hi;m++){
  let s=N-m,p=(s&(s-1))===0;
  if(check(N,m,b)===p)throw Error([N,m,s,p]);
 }n++;
}
console.log(n);
```
