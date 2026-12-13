# Exact limiting price and a secondary finite resonance off the geometric locus

[Riemann's exact finite geometric resonance](https://github.com/eliottcassidy2000/math/commit/9455a1399d6d1fdcbb532d51d796da3405ecebe3) and [Cauchy's asymptotic geometric locus](https://github.com/eliottcassidy2000/math/commit/279d59704a292d0c267149570865adf825018) distinguish compatibility from incompatibility. [Shannon's infinite-tail formula](https://github.com/eliottcassidy2000/math/commit/c3c6505a5cf6ff55fd70e170a48f1f358295bcec) prices the limit via a variational problem. Here is an actual value on an unequal positive-dimensional chamber, including a finite resonance **above** the geometric minimum.

Let three retained positive path totals be a,b,c and W=a+b+c. Assume a<=5c, b<=3c, W>8c, a>W/2 and b>W/4. For n pieces write D_n for the least surcharge per lie, so the exact adaptive budget for a given optimum split is (e+1)W+eD_n. Then
```
D_n >= (W-4c)/(2^(n-1)-1)  (n>=4),
lim_(n->infinity) 2^n D_n = 2W-8c.
```
In particular the limit relative to the original geometric bound is 2-8c/W>1. For the costs **(5,3,1)** its value is **10/9**, and the finite stronger bound D_n>=10/(2^n-2) is attained **exactly for n=1 mod 4, n>=5**. This is a secondary four-phase resonance for incompatible old prices.

## Force the three terminal pieces before pricing the tail

Write x_1>=...>=x_n for the pieces in descending order and T_j=W-sum_(i<=j)x_i. By the surcharge constraint x_j<=T_j+D. Thus T_1 >= (W-D)/2 and T_2 >= (W-3D)/4. Also T_j <= (2^(n-j)-1)D: the bottom n-j pieces, filled in ascending order, cannot grow faster than doubling.

Put D_*=(W-4c)/(2^(n-1)-1) and suppose D<=D_*. Then x_1 >= W-(2^(n-1)-1)D >=4c, so x_1 belongs to a; that path now needs at most c. And x_2>=T_1-(2^(n-2)-1)D >= W/2-(2^(n-2)-1/2)D >=2c, so it must belong to b, which also now needs at most c. Every remaining piece is at most c. Hence
```
 (2^(n-3)-1)D >= T_3 >= T_2-c >= (W-3D)/4-c.
```
This gives D>=D_*. At equality all inequalities here are equalities, so x_1=(W+D_*)/2, x_2=(W+D_*)/4, x_3=c, and the bottom n-3 pieces must be an exact geometric progression. The proof works for any feasible subdivision using at most n pieces (zero-padding if appropriate).

## The infinite upper witness

Take descending head W/2,W/4,c on paths a,b,c respectively. Its remaining mass T=W/4-c is greater than c because W>8c. Finish with the infinite geometric tail T/2,T/4,..., each digit assigned to a or b by complementary binary expansions of their normalized remaining masses. This list is descending since T/2<=5c/8 by W<=9c, and each piece is at most its remaining tail. The normalized tail value sup_j 2^j T_j is exactly 8T=2W-8c: it equals W at j=0,1,2 and 8T from j=3 onward. The infinite-tail formula (or its truncation and per-path correction) gives the matching limiting upper bound.

## The exact four-phase finite obstruction

For (5,3,1), equality forces the third piece onto the price-one path: the first two paths' remainders are (1-D_*)/2 and (3-D_*)/4, both below one. Dividing the price-five remainder by D_* gives (2^(n-2)-3)/5, an integer iff n=1 mod 4. When it is integral, the two remainder multiples sum to 2^(n-3)-1, so their bits partition the bottom geometric pieces. Conversely every equality bank must be that progression, so integrality is necessary. The smallest admissible n is 5 and the largest bottom piece is <=1 for every such n, so the order conditions hold. The exact finite value in the other residue classes is not asserted here.

## Integer replay

```js
function ck(x,n){if(!x)throw Error(String(n))}
const r=[];
for(let n=5n;n<=41n;n++){
 const q=(1n<<(n-1n))-1n; // D=5/q, use units 1/(4q)
 const d=20n,a=18n*q+10n,b=9n*q+5n,c=4n*q;
 const remA=20n*q-a,remB=12n*q-b;
 const fits=remA%d===0n&&remB%d===0n;
 ck(fits===(n%4n===1n),n);
 if(!fits)continue;
 const A=remA/d,B=remB/d;
 ck((A&B)===0n && (A|B)===(1n<<(n-3n))-1n,n);
 let pieces=[];
 for(let j=0n;j<n-3n;j++)pieces.push(d<<j);
 pieces.push(c,b,a);
 let paid=0n,max=0n;
 for(const x of pieces){if(x-paid>max)max=x-paid;paid+=x;}
 ck(paid===36n*q&&max===d,n);
 r.push(Number(n));
}
console.log(r);
```
