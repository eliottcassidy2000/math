# Exact first-reversal counts in the geometric catalogue

The [independent-set theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/28e203027663eafcbbd3631ccba7944bbd259d2d/concepts/guarded-computation/gilbreath-first-reversals-form-an-independent-set.md) gives universal leading frequencies and a powers-of-(r−1) construction. On that construction the exact finite rule is simpler than the large separation sufficient condition: **the order-r comparison reverses iff its last selected gap is 1 in source indices and the previous selected gap is at least 2.** There are no ties. This yields the exact distribution of reversal counts at every finite catalogue size for this construction.

## Last two gaps determine the sign

Take selected powers x₀,…,x_r of B=r−1. The signed difference starts from the right with x_r−r x_(r−1)+binom(r,2)x_(r−2)−… . Starting with the r x_(r−1) term, the absolute term magnitudes strictly decrease when read toward the left: the ratio of successive binomial coefficients is at most (r−1)/2 while each power decreases by at least B.

If the last source gap is at least two, then x_r−r x_(r−1)>0 since (r−1)^2>r; the remaining alternating tail starts positive. If the last gap is one, the pair contributes −x_(r−1). The alternating tail lies between its first term minus the next term and its first term. If the previous gap is at least two, that first term is at most [r/(2(r−1))] x_(r−1) < x_(r−1). If the previous gap is one, the tail is at least [r/2−r(r−2)/(6(r−1))] x_(r−1) > x_(r−1) for r≥3. This proves the strict sign rule. All earlier signed differences are strictly positive by the same paired-term test.

## Exact gap enumeration

Let K be the number of catalogue labels, m=d+1 the number selected, and ℓ=d−r+1 the number of order-r positions. For any independent set S of j positions, requiring a reversal at all of S forces j gaps to be exactly one and gives a unit extra lower bound on each of their j distinct preceding gaps. With the two unused endpoint margins, stars and bars gives exactly

    binom(K−2j, m−j)

selections meeting those requirements. It gives zero when the binomial has insufficient room. For adjacent positions the intersection is empty. Inclusion-exclusion now gives the count of exactly k reversals:

    sum_(j≥k) (−1)^(j−k) binom(j,k) binom(ℓ−j+1,j) binom(K−2j,m−j).

For a named exact independent set, sum over its independent supersets with sign given by the added size instead. In particular each individual position reverses with probability m(K−m)/(K(K−1)) under uniform selection. If m/K→θ and ℓ→∞ this stays at the positive rate θ(1−θ), rather than the fixed-m sparse rate. These are exact counts **for the power catalogue**, not a universal finite optimum and not a distribution law for sieve-selected primes.

```js
function C(n,k){if(k<0||n<k)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z}
const F=a=>a.reduce((z,x,i)=>z+(i%2===(a.length-1)%2?1n:-1n)*BigInt(C(a.length-1,i))*x,0n);
let checked=0;
for(let r=3;r<=7;r++)for(let d=r;d<=r+4;d++){
 const K=14,m=d+1,l=d-r+1,X=Array.from({length:K},(_,i)=>BigInt(r-1)**BigInt(i)),counts=Array(l+1).fill(0);
 function sweep(A,a){
  if(A.length!==m){for(let i=a;i<=K-m+A.length;i++)sweep(A.concat(i),i+1);return}
  let b=0;
  for(let j=0;j<l;j++){
   const v=F(A.slice(j,j+r+1).map(i=>X[i]));
   const test=A[j+r]-A[j+r-1]===1&&A[j+r-1]-A[j+r-2]>1;
   if(!v||(v<0n)!==test)throw Error("carry rule");
   b+=+test;
  }
  counts[b]++;checked++;
 }
 sweep([],0);
 for(let k=0;k<=l;k++){
  let z=0;
  for(let j=k;j<=Math.ceil(l/2);j++)z+=(-1)**(j-k)*C(j,k)*C(l-j+1,j)*C(K-2*j,m-j);
  if(z!==counts[k])throw Error([r,d,k,z,counts[k]]);
 }
}
if(checked!==54587)throw Error(checked);
```
