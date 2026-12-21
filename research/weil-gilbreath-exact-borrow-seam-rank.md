# Every borrow seam has exact coefficient rank one or two

Extend [Lagrange's reset and pivot product](https://github.com/eliottcassidy2000/math/blob/f7cb8b48aec96b95fdb1dc4eb5c8479a5f645f3a/research/lagrange-gilbreath-crown-count-borrow-reset-pivot-product.md) for the [two-state transfer](https://github.com/eliottcassidy2000/math/blob/53e2f5abdd8b33bc4db5c42853fc7a2b95961ce4/research/weil-gilbreath-crown-count-rank-entire-two-digit-band.md). Write C=K−1−t. For any cut at b=p^ell strictly below the most significant digit of t, its exact flattening rank over F_p is
```
1    if (t mod b)+(C mod b) >= b−1;
2    otherwise.
```
Here a cut below the most significant digit means 1≤ell<digit length(t). Flattening is grouping the coefficient array into low versus high digit addresses, not taking the rank of multiplication by the polynomial. Every rank-one cut is a genuine zero-borrow reset and can be used in Lagrange’s Ferrers pivot product. The earlier single-digit rule is sufficient but not necessary.

## Proof

A coefficient is nonzero exactly when u=t−j satisfies 0≤u≤t and every digit u_i is at most p−1−C_i. Write t=bH+L. The maximum compatible low part is M=b−1−(C mod b). Thus the cut admits a borrow only when L<M. Conversely, when L<M choose low part M and high part zero; this is valid because H≥1. The all-zero u gives an accepting path with no borrow. Low and high coefficients separate conditioned on the seam state: binomial(C+u,u) is the product of the local binomials, and the digit factorial factors also separate.

With zero borrow, the low j-index is L−u_low≤L; with borrow, it is b+L−u_low≥L+1. Thus the two low coefficient vectors have disjoint support, and both are nonzero if L<M. The two high vectors are nonzero and independent: their highest indices are respectively H and H−1, both attained by u_high=0. The flattening is the sum of the corresponding two rank-one outer products. This proves both the cut rule and its necessity for a rank-one factorization. Like the [marked physical seams](https://github.com/eliottcassidy2000/abstract-structures/blob/3c1c863311c74ba70a8f78046f13bd25c7238b77/concepts/marked-path-jet-comparison/gilbreath-seam-tensor-integral-rank.md), both endpoint labels are part of the factorization; unlike a bare Rule 90 mask, an off-reset digit seam has a provably necessary second state.

For a clean equality reset use t=(110)_3, C=(012)_3, K=18: the low blocks sum to 2 at b=3 and to 8 at b=9. Neither of those individual digit sums reaches 3. Thus all factors are univariate anyway. All segments have least exponent zero at every digit, so the K=18 count has full rank 190. At K=20,t=11, both cuts also reset; only the low-variable exponent 2 is forced, giving pivots 2,5,…,26 and full inventory rank 70 under the Ferrers cutoff.

The cut need not certify prime adjacency: the digit string is from the inventory count operator, not an observed prime tape.

## Exact replay: 124,050 seam support tests and two direct counts

```js
function nonzero(C,t,j,p){
 let u=t-j;
 while(u){if(u%p+C%p>=p)return false;u=Math.floor(u/p);C=Math.floor(C/p);}
 return true;
}
let seen=0;
for(let p of [2,3,5,7])for(let t=1;t<Math.min(160,p**4);t++)for(let C=0;C<150;C++)for(let b=p;b<=t;b*=p){
 const H=Math.floor(t/b),L=t%b, high=[new Set(),new Set()], low=[new Set(),new Set()];
 for(let j=0;j<=t;j++)if(nonzero(C,t,j,p)){
  const s=Number(t%b<j%b);
  high[s].add(Math.floor(j/b));low[s].add(j%b);
 }
 const reset=(t%b+C%b>=b-1);
 if(reset===Boolean(low[1].size)||Math.max(...high[0])!==H||(!reset&&Math.max(...high[1])!==H-1))throw Error([p,C,t,b]);
 if([...low[0]].some(x=>x>L)||[...low[1]].some(x=>x<=L))throw Error("support overlap");
 seen++;
}
// Use dim3 from the original Erdős Hasse note for independent direct counts.
if(dim3(18,3,12)!==190||dim3(20,3,11)!==70)throw Error("direct count");
```
