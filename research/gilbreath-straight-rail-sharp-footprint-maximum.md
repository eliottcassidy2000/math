# Exact maximum odd footprint of a straight-rail toll

The [straight-rail footprint](https://github.com/eliottcassidy2000/math/blob/ec49583318dd34f3f62e55ba406bb834da90b622/research/gilbreath-straight-rail-exact-sierpinski-odd-mass.md) bounds one odd toll in a dyadic length R=2^m by 3^m cells. Its **exact** maximizing toll can be found in m recursive steps and has leading coefficient only 3/7 of that bound.

Put W_m(k)=#{(j,u):j≤k, u≤2^m−1−k, j & u=0} for 0≤k<2^m. Let C_m(k)=Σ_(j=0)^k 2^(m−popcount(j)). Both count actual footprint cells, not a random model. W is symmetric under k↦2^m−1−k, and C is strictly increasing.

If H=2^(m−1), fixing the highest binary digit in either j or u gives
```
 W_m(k) = W_(m−1)(k) + C_(m−1)(k)    (0≤k<H).
 C_m(H+j)=2·3^(m−1)+C_(m−1)(j),      C_m(j)=2C_(m−1)(j).
```
For real a,b≥0 define F_m(a,b)=max_k [W_m(k)+a C_m(k)+b C_m(2^m−1−k)].
By reflection exchange a,b when needed to make a≥b. Then the upper member of every reflected pair is at least as good as the lower, because C is increasing. In the upper half k=H+j, substitution yields
```
 F_m(a,b)=2a·3^(m−1)+F_(m−1)(a,1+2b),    a≥b.
 F_0(a,b)=1+a+b.
```
The unconditional maximum is F_m(0,0). The recursion also identifies a maximizing index by retaining the chosen half at each step, reflecting when the coefficients are exchanged. An exact integer replay is:
```js
function F(m,a=0n,b=0n){
 if(!m)return 1n+a+b;
 if(a<b)[a,b]=[b,a];
 return 2n*a*3n**BigInt(m-1)+F(m-1,a,1n+2n*b);
}
console.log(Array.from({length:12},(_,i)=>String(F(i+1))));
```
It gives 2,5,13,37,107,317,943,2821,8447,25325,75943,227797. The coefficients in successive calls begin (0,0),(1,0),(1,1),(3,1),(3,3),(7,3),(7,7), continuing with the same two-cycle pattern: the larger coefficient at recursion depth d is 2^ceil(d/2)−1. Hence the leading normalized coefficient is
```
 lim F_m(0,0)/3^m
 = (2/3) Σ_(d≥0) (2^ceil(d/2)−1) / 3^d = 3/7.
```
The truncation and the final term contribute O(2^(m/2)), so the exact one-toll footprint improves the height-to-mass conversion asymptotically by a factor 7/3. For a straight rail with several odd siblings, summing their named footprints is an upper bound because the actual supports combine by XOR. The sharper constant applies only to mass inside that rail's own sibling triangle. It does not control turns or prove Gilbreath's conjecture.
