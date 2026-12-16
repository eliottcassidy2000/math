# The priciest shortest Gilbreath orientation is a boustrophedon

Among d+1 increasing integer labels, a strict profile prescribes the sign s_r of every signed difference of a given order r, with s_1=+. For each profile take the minimum diameter of a catalogue that realizes it. The [mixed-profile minimum](https://github.com/eliottcassidy2000/math/blob/f1e18ca68e3520c9781e4140bc5b9e2b97e45c25/research/gilbreath-minimum-diameter-mixed-d-plus-one-catalogue.md) asks for the cheapest turn. This note asks for the most expensive profile to realize minimally.

**The unique maximizers up to reflection are the period-four signed profiles ++--++--... and +--++--+...**, truncated to length d. Their worst minimum diameter D_d has exponential generating function
```
Σ_(d≥0) D_d x^d/d! = exp(x)(sec(x)+tan(x)−1).
```
It begins 0,1,3,8,23,76,293,1308,6663. In particular the worst minimum is factorial-scale, even though the least mixed minimum is only exponential. The asymptotic is
```
D_d ~ 2 exp(π/2) (2/π)^(d+1) d!.
```
This is about strict signed profiles at exactly d+1 labels, not orientations selected by a consecutive-prime sieve.

## Why the expensive word always turns

Put absolute values on the signed rows. Two adjacent entries of row r differ by the next row entry with sign s_r s_(r+1). Given a complete profile, backwards integration from the singleton 1 and then from the smaller endpoint 1 in each lower row gives its unique coordinatewise minimum. Larger top or endpoint values can only add positive increments. The catalogue diameter is the sum of its gap row.

Sort each row ascending. In the next integration the sorted new row consists of 1 followed by 1 plus the successive prefix sums in either ascending or descending input order. Descending inputs maximize every sorted output coordinate. The operation is coordinatewise monotone in the input sorted row. Thus choosing descending inputs at every step maximizes the final sum. Once the input has at least two entries it is strictly increasing when sorted; an ascending step then loses strictly at the first nontrivial prefix, and the loss propagates to the final sum. This proves uniqueness of the maximizing integration choices apart from the direction of the first, singleton step. Descending inputs mean successive integration directions alternate, i.e. the signs s_r s_(r+1) alternate. Starting with s_1=+ gives the two listed words, which are exchanged by reflecting the catalogue and reversing label order.

## The generating function directly from the two-dimensional recurrence

Let T(n,k), 0≤k≤n, be the sorted greedy row of length n+1, starting at T(0,0)=1. Its rule is
```
T(n,0)=1,
T(n,k)−T(n,k−1)=T(n−1,n−k).
```
Define F(x,y)=Σ T(k+l,k) x^k y^l/(k! l!). Then (∂_x−∂_y)F(x,y)=F(y,x), and F(0,y)=exp(y). With u=x+y, v=x, the function G(v)=F(v,u−v) consequently satisfies G′(v)=G(u−v), so G″(v)=−G(v). Its initial values are exp(u) and F(u,0). At v=u this gives
```
(1−sin u) F(u,0)=exp(u) cos u.
```
The diameter D_d is the sum of the length-d row, namely T(d,d)−1. Subtract exp(x) to obtain the displayed series. Its nearest pole is at π/2 with singular part 2 exp(π/2)/(π/2−x); the apparent pole at −π/2 is removable. Coefficient extraction gives the asymptotic.

```js
let T=[1n],D=[0n];
for(let n=1;n<=8;n++){
 let u=[1n];
 for(const v of T.slice().reverse())u.push(u.at(-1)+v);
 T=u;D.push(T.at(-1)-1n);
}
console.log(D.map(String).join(","));
```
Archive comparisons: Moore pentagon occupancy keeps a shared integer budget, independent Schur clock reserves track how a product is realized, and complementary tame/wild Tate scales recover what neither quotient sees alone. The proof here uses ordered prefix sums and the reflected generating recurrence.
