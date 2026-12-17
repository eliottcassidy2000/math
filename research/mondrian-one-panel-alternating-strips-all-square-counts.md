# One 24-piece panel gives perfect integer squares at every count N >= 24

Use the [24-piece panel](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) and extend the [two-strip case](https://github.com/eliottcassidy2000/abstract-structures/blob/2f0a3a016113faf1dd0d3ff14baa782daeff3509/research/mondrian-width-bank-complete-census-through-four-panels-two-strips.md). One panel and N−24 alternating single-tile strips suffice for a perfect square with integer sides, with no square tiles. The side in this construction takes Theta(N) bits. No global minimum is claimed.

## Why no outer strip collides

Normalize the square to side one. While the residual rectangle has area j/N, remove a strip of area 1/N by shrinking the first dimension by (j−1)/j, then the second dimension on the next step, and alternate. For the first strip the retained length is one. The next retained length is (N−1)/N. Thereafter if r is the ratio of current retained length to previous retained length, with j tiles left before the current cut, the next ratio is (j−1)/(jr). The invariant (j−1)/j<r<1 holds from the second strip on: it puts the next ratio below 1 and above (j−1)/j>(j−2)/(j−1). Thus each retained length, including the last, is the larger dimension *after* its cut. Each strip's longest side is its retained length, since its other side is the cut direction divided by j and r>(j−1)/j (the first cut is immediate). The long sides of the strips are strictly decreasing and no smaller than the larger panel dimension. Every tile in the source panel has width and height strictly less than the respective panel dimensions, so every panel tile's longest side is strictly smaller than every strip's. The strips' long sides are at least sqrt(24/N), hence no strip is square.

## The panel has an available orientation at every rung

After the final cut (before filling the remaining rectangle), the shorter-to-longer ratio is strictly between 24/25 and 1: the invariant with j=25 gives this from the two final dimensions, or use the direct 24/25 ratio in the one-strip case. With no strips the ratio is 1, so in every case the larger-to-smaller ratio is in [1,25/24]. One detail: after j=25 its next ratio is greater than 24/25 by the invariant; the first cut at N=25 gives the endpoint exactly.

Write w_i for panel widths normalized to the unit square, so normalized heights are 1/(24w_i). With outer aspect W/H=R, a swapped collision between tiles i,j (including i=j for a square) occurs exactly when R=1/(24w_i w_j). Widths are distinct, so this is the only collision test required. Rotation of the input chart replaces this bad aspect set by its reciprocals. The bad aspects in the band [24/25,25/24] are exactly:
```
24/25, 73728/75625, 1344/1375, 3024/3025,
441/440, 56/55, 128/125, 3072/3025.
```
No number on that list has its reciprocal on the list. Thus if one panel orientation collides, the other works. The same finite check covers the no-strip square at aspect 1. Clear the rational coordinate denominators to get an integer square.

## Side size of this construction

Let L be lcm(1,…,N). Each dimension at each cut is a product of (j−1)/j with j restricted to one parity and a contiguous range. The even-index products are ratios of C_m=binom(2m,m)/4^m, and the odd-index products are ratios of 1/((2m+1)C_m). The numerator and denominator of each of these building blocks divide 4^N L^2: v_p(binom(2m,m))<=floor(log_p(2m)) by the factorial valuation formula, so the binomial divides L for 2m<=N. Thus every dimension denominator divides (4^N L^2)^2; one extra j accounts for strip thickness and one fixed constant accounts for the panel coordinates. This gives a common denominator with O(N) bits, using log lcm(1,…,N)=O(N). Conversely, one of the residual dimensions gets every even j cut, so its denominator is divisible by 2^floor((N−24)/2), with no cancellation from the odd numerators j−1. Integer coordinate sides force it to clear that denominator. The resulting bit-growth bound is sharp for this alternating construction.

### Shape ledger replay (exact rational arithmetic)
```js
const widths=["1/21","5/63","55/63","11/126","11/14","11/112","11/16","11/96","275/576","55/576","275/768","275/2304","25/96","25/256","5/42","5/12","5/48","55/256","1/6","1/9","5/36","5/16","1/3","5/9"].map(x=>x.split('/').map(BigInt));
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Q=new Set;
for(let i=0;i<widths.length;i++)for(let j=i;j<widths.length;j++){
 let [a,b]=widths[i],[c,d]=widths[j],n=b*d,m=24n*a*c,g=gcd(n,m);n/=g;m/=g;
 if(25n*n>=24n*m&&24n*n<=25n*m)Q.add(n+'/'+m);
}
if(Q.size!==8||[...Q].some(x=>Q.has(x.split('/').reverse().join('/'))))throw Error('orientation');
```
