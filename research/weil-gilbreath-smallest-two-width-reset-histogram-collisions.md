# The first two-width reset collisions have seven entries

[Cauchy's sharp moment result](https://github.com/eliottcassidy2000/math/blob/83c750a175193cd6026a86b9ced787818eda7729/research/cauchy-gilbreath-sharp-normalized-slope-recovery.md) gives rational two-slope histograms that agree on the first two coefficients with nine entries each. Using the [prime-factor register](https://github.com/eliottcassidy2000/math/blob/2cf498050389135bcb64e094433fcc9e5e82c5ec/research/weil-gilbreath-reset-first-two-coefficients-prime-factor-register.md), the smallest equal-mass collision has **seven** entries when all widths are integers in [97,932], the numeric range containing the four named tape histograms. There are precisely **68** unordered collisions at that mass, all dilations of one pattern:
```
A: one 2D and six 6D
B: three 3D and four 8D,        49 ≤ D ≤ 116.
```
For example D=51 yields widths 102,306 versus 153,408. There are no collisions of mass eight, and the 20 collisions at mass nine are precisely the dilations of the dyadic witness (one D, eight 4D versus five 2D, four 8D), with 97≤D≤116.

This concerns abstract integer histograms with at most two distinct widths each, not realizability by the hub tape. If multiplicities must be even, as forced by the reflection a↔−a on the actual unit classes, the minimal abstract collision has **14** entries per histogram, obtained by doubling. One can keep the total number of classes fixed at a larger even value by adding the same mass to both histograms, but that generally adds a third width.

## Exact comparison

For the seven-entry family, both sides have reciprocal sum 3/(2D). The valuation-weighted logarithm sum agrees because
```
(1/2) log(2D) + log(6D) = log(3D) + (1/2) log(8D).
```
The arithmetic is the identity (2D)(6D)²=(3D)²(8D), not an approximation to logarithms. The next term separates them by normalized recovery, or by the strict curvature of the corresponding log-square moment.

To exhaust smaller integer masses, fix n and enumerate (x,y,k) with 97≤x<y≤932 and 1≤k<n, giving k occurrences at x and n−k at y. A genuine collision cannot share a width: its signed difference would be supported on at most three widths, and the functions 1, u, u log u (u=1/d) are independent on any three distinct nodes by strict convexity. A one-width histogram cannot collide either, by the same argument. Bucket the rational reciprocal sums, compare them exactly by cross-multiplication, and compare every prime valuation after clearing the four denominators. The bucket key is only a speed filter; equal fractions necessarily share a bucket. With 836 possible widths and n≤9 the packed integer keys and all cross products are exact in JavaScript. The 68 and 20 explicit dilations already account for every hit of their respective masses.

The mechanism is related to the [transport lattice normalization](https://github.com/eliottcassidy2000/math/blob/f37e2ed25b2929e9a633f48b2fbfc9579c962d5c/research/weil-septenary39-signed-integer-span.md) and [tied-gap two-letter atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fed58a75b893e97412923b241cfba7f9978ac613/abstract-concepts/gilbreath-hub-two-letter-tied-gap-cutoffs.md): finite admissibility restrictions change what an observer can forget. The [odd-part directions in shared grid comparisons](https://github.com/eliottcassidy2000/absolute-shtuka/blob/099afd17710335716b62ad6835cadd8c459f6094/sources/project-zeros-mixed-grid-rounding-gram-angular-criterion.md) suggest not restricting a search to one dyadic ladder; the early collision indeed uses both 2 and 3 in a multiplicative identity, not just powers of two. It does not transfer to actual prime runs or to an arithmetic shared-source chart.

## Replay

```js

function census(lo,hi,n,stop=false){
 const OR=[],PP=[],S=[];
 for(let d=lo;d<=hi;d++){
  let x=d,F=[];for(let p=2;p*p<=x;p++)if(x%p===0){let e=0;while(x%p===0){x/=p;e++;}F.push([p,e]);}if(x>1)F.push([x,1]);S[d]=F;
  for(let e=d+1;e<=hi;e++){OR.push(d);PP.push(e);}
 }
 const q=OR.length*(n-1), Q=2**Math.ceil(Math.log2(q)), A=new Float64Array(q);
 const z=(a,b)=>b?z(b,a%b):a;
 const MD=2**30;
 function coeff(i){const k=(i%(n-1))+1,j=Math.floor(i/(n-1)),a=OR[j],b=PP[j];return [a,b,k,k*b+(n-k)*a,a*b];}
 for(let j=0;j<OR.length;j++){
  const a=OR[j],b=PP[j],d=a*b;
  for(let k=1;k<n;k++){const v=k*b+(n-k)*a,g=z(v,d), h=((v/g)*2**20+d/g)%MD,i=j*(n-1)+k-1;A[i]=h*Q+i;}
 }
 A.sort();
 let hits=0,witness=null;
 for(let j=0;j<A.length;){
  let k=j+1,h=Math.floor(A[j]/Q);while(k<A.length&&Math.floor(A[k]/Q)===h)k++;
  for(let a=j;a<k;a++)for(let b=a+1;b<k;b++){
   const [x,y,i,U,V]=coeff(A[a]%Q),[z,w,h,u,v]=coeff(A[b]%Q);
   if(x===z||x===w||y===z||y===w||U*v!==u*V)continue;
   const T=new Map();
   for(const [d,c] of [[x,i*y*z*w],[y,(n-i)*x*z*w],[z,-h*w*x*y],[w,-(n-h)*z*x*y]])for(const [p,e] of S[d])T.set(p,(T.get(p)||0)+e*c);
   if([...T.values()].every(v=>!v)){
    hits++;if(!witness)witness=[[x,i,y,n-i],[z,h,w,n-h]];
    if(stop)return {hits,witness};
   }
  }
  j=k;
 }
 return {hits,witness};
}

const hit=Array.from({length:8},(_,i)=>census(97,932,i+2).hits);
if(hit.join()!=="0,0,0,0,0,68,0,20")throw Error("collision census");
```
