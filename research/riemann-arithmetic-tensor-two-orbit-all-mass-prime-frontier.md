# One-outliers exhaust the two-orbit prime-clock frontier at every mass

Use the [marked prime-clock setup](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/research/riemann-arithmetic-tensor-two-orbit-leakage-linear-frontier.md): p=3 mod 4, two sign-complementary character orbits, one omitted edge from each. For **every prime p>=11** in this class, every integral mass m>=2 and any such two omitted marks, the split-support Pareto frontier consists solely of one-outliers. In fact each measure with at least three occupied sites is strictly worse in each coordinate than **every** one-outlier. For the original 1:2 marks this preserves exactly (p+1)/4 choices at all masses, joining the [separate all-mass seven-clock result](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md).

## Jensen after retaining the orbit

Write the integer weights as w_x with total m and P=sum_{x<y} w_x w_y. Three or more occupied sites imply P>=2m−3, with equality at (m−2,1,1). For a good character k, put t_k=1−|mu_hat(k)|². Direct expansion gives
```
t_k = (4/m²) sum_{x<y} w_x w_y sin²(pi k(x−y)/p).
```
A full orbit contains one k from each sign pair, so for each nonzero x−y the sine-square sum is p/4. Omitting one edge loses at most 1. Thus on every good orbit, with (p−3)/2 remaining terms, Jensen gives the lower bound
```
L >= −(p−3)/4 · ln(1−2(2m−3)(p−4)/(m²(p−3))).
```
A vanished coefficient simply gives infinite cost.

Every one-outlier has full orbit cost (1/2)ln[m^p/((m−1)^p+1)]. To see this evaluate the all-character product of (m−1)+zeta^k, then pair conjugates. Removing an edge only reduces that cost. The full cost is strictly below (p/2)ln[m/(m−1)]. The Jensen lower bound is at least this latter upper bound for p>=19, m>=3, and for p=11, m>=4. Indeed write t=1/m, a=2(p−4)/(p−3), b=2p/(p−3). The required comparison is f(t)>0, where
```
f(t)=(1−t)^b − (1−2at+3at²).
```
For p>=19, f''<0 on [0,1/3], f(0)=0, and f(1/3)>0 already at p=19 by 2^19·8^8>3^27. Increasing p only improves the endpoint inequality. For p=11 use [0,1/4] and the corresponding endpoint inequality 3^11·64^4>4^11·29^4. Strict concavity gives the comparison throughout each interval.

## The remaining p=11, m=3 check

It is enough to check *every* possible omitted sign-pair, not only marks 1 and 2. Multiplying the triple sites by the marked nonzero frequency normalizes that missing frequency to absolute index one and maps the full orbit to one member of every sign pair. Thus use the good absolute indices {2,3,4,5}. Translate a triple to {0,x,y}, 1<=x<y<=10. Upper-bound cos(2 pi j/11) for j=0,...,5 by [1000,842,416,−142,−654,−959]/1000. These rational bounds follow by using pi>3.14159 on [0,pi] and the even degree-16 Taylor upper bound for cosine (pi bound also follows from the alternating Machin formula). The squared Fourier products are bounded by the integer products here:
```js
const U=[1000,842,416,-142,-654,-959];
let max=0n;
for(let x=1;x<11;x++)for(let y=x+1;y<11;y++){
  let z=1n;
  for(const k of [2,3,4,5]){
    const c=t=>{const j=k*t%11;return U[Math.min(j,11-j)];};
    z*=BigInt(3000+2*(c(x)+c(y)+c(y-x)));
  }
  if(z>max)max=z;
}
if(max!==38446105109760n || !(max*3n**11n<2049n*9000n**4n))throw Error("bound");
```
So even the largest triple product on the good orbit is below the squared *full*-orbit one-outlier product 2049/3^11. This proves strict coordinatewise domination in the last case.

Finally for a two-site split with weights a,b, each squared modulus is 1−(4ab/m²)sin²(pi k d/p). For fixed d this is maximized by (m−1,1). Among one-outliers the full orbit cost is independent of d, and each missing mark subtracts a strictly increasing function of its absolute phase, for every m>=2. Their Pareto order is therefore the same centered-residue record order as at mass two. This is not a statement for three or more separate orbits, where the [Fano triple](https://github.com/eliottcassidy2000/math/blob/5e196f499f1fc95826f71878d7102b81281aa820/research/arithmetic-tensor-fourier-leakage-convex-versus-deterministic-fano.md) changes the answer, or for actual arithmetic prime comparisons.
