# The square-root separation scale for sevenfold-profile collisions is sharp

For the collapsed [sevenfold synchronized read](https://github.com/eliottcassidy2000/math/blob/4b5835c90f32fb351961f36fbde526501027082c/research/chan-pak-sevenfold-tail-absorption-and-all-moduli-thinness.md) put B(v)=22(v+1)+9g(v). Strengthen the [square-root lower bound](https://github.com/eliottcassidy2000/math/blob/9306a49e8e22e53a77b0acd3930c0f50100145ee/research/euler-chan-pak-sevenfold-profile-collisions-separate.md):
```
liminf d/sqrt(v) >= 9/sqrt(124) = 0.8082238591...,
```
over any sequence of collisions B(v)=B(v+d) with v tending to infinity. There are explicit infinitely many collisions with d/sqrt(v) tending to 0.8460151047..., so the square-root exponent is optimal. Both addresses in the constructed pairs are even. We are not determining the best constant or the collision density.

## A sign-sensitive reversal lower bound

Write R(v)=sum_(i>=0) v_i 2^(-i-1) for the low-to-high reversal fraction, and r(v)=1−R(v). A collision has d divisible by 9. For d=O(sqrt(v)), the earlier separation implies d>>sqrt(v); using g(w)=w r(w)+O(log w) at w=v,v+d and subtracting the readout gives
```
v [R(v+d)−R(v)] = (22/9+r(v+d))d + O(log v).
```
In particular the reversal difference is positive for large v. Cases with d/sqrt(v) unbounded cannot lower the limit inferior, so this is the relevant sign.

Strip the common low s=v_2(d) bits from both addresses, and put D=d/2^s. The remaining smaller address is even and the larger odd (otherwise the first differing reversal bit gives the wrong sign). Write them as 2a and 2b+1, so b−a=(D−1)/2. Put n=(D−3)/2; n is a positive integer congruent to 3 modulo 9. In low-bit arithmetic, the digit sums b_i+(1−a_i) represent n modulo every power of 2. If they first differ from n_i at position i, the difference is +2, by parity and absence of earlier carry. Its reversed weight exceeds the entire possible later deficit against the 0/1 digits of n. Therefore
```
R(b)+1−R(a) >= R(n),
d [R(v+d)-R(v)] >= D R(n)/2 = (n+3/2) R(n).
```
The nonzero n cannot be a power of two. If its two highest set bits are separated by g>=1, keeping only those two bits already gives n R(n)>=(2^g+1)^2/2^(g+1)>=9/4. The other digits only increase the product. Combine with the absolute count equation and r<=1 to obtain the stated limit inferior, sqrt((9/4)/(31/9))=9/sqrt(124).

## A repeated physical collision at the square-root scale

Use eleven-bit suffix bases A=1022 and A'=1121; their ordinary difference is 99 and their reversed integer difference (without complement) is 51. Their apex reads are 513 and 535. For each j>=3 with j≡3 mod 8 set
```
t = (341·2^j−76)/51,
v = (2048t+1022)·2^j,
w = (2048t+1121)·2^j.
```
Here t is an even integer: at j=3 the numerator is 2652, divisible by 102, and 2^j repeats modulo 102 every eight steps for positive j. Split the low 11+j bits at the common high prefix t. The [exact apex split reader](https://github.com/eliottcassidy2000/math/blob/1d76e28af96610f7ce5a7f4a13278c54cf462445/research/chan-pak-exact-target-inversion-by-reversed-suffix.md) gives a cross contribution of -51t to g(w)-g(v); the boundary parity term vanishes because t is even. Appending j zeros to both low bases makes their own g difference 99·2^j−76 (the original difference is 22, plus the parity adjustment 1 and 99(2^j−1)). Consequently
```
B(w)-B(v) = 9(341·2^j−76−51t)=0.
```
At j=3 the addresses are 860144 and 860936, both giving 26181537. Since v is asymptotic to (2048·341/51)4^j, the ratio limit is sqrt(99²·51/(2048·341)). In particular a stronger power than sqrt(v) cannot hold uniformly.

Exact replay:
```js
function g(w){let z=1n;while(w){const u=w>>1n;if(!(w&1n))z+=u+(u&1n);w=u;}return z;}
const B=w=>22n*(w+1n)+9n*g(w);
for(let j=3n;j<=163n;j+=8n){
  const r=1n<<j,t=(341n*r-76n)/51n;
  const v=(2048n*t+1022n)*r,w=(2048n*t+1121n)*r;
  if((341n*r-76n)%102n!==0n||B(v)!==B(w))throw Error("collision");
}
```
These are genuine equality collisions of the Hamilton-count read, not isomorphisms of the underlying tournaments or a Chan–Pak coverage proof.
