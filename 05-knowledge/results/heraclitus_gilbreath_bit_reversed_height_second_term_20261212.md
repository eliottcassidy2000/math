# The bit-reversed chamber loses m log m bits from the quadratic height

**Proved.** If H_(2^m) is the minimum largest positive integer gap in [Lagrange's all-width bit-reversed sign chamber](https://github.com/eliottcassidy2000/math/commit/3829f96fdc955675873d47b21b815c3a3573519d), then

    log_2 H_(2^m) = (1/2)m² − m log_2 m + O(m).

Thus the earlier leading-order estimate has a definite negative second term. The same transfer gives an exact calculation polynomial in m without visiting a triangle of width 2^m. This is the cost of a prescribed comparison chamber, not a lower bound for every Gilbreath switch.

## Convert the signed two-rail chart to scalar paths

Use the notation and identity from Lagrange: the cone-positive rail operator K_m on width 2^m has scalar block form A(x)=[[0,1],[x,2x]] with x=K_(m−1). The minimal tape's rail inputs are (X_(m−1),(I+K_(m−1))X_(m−1)), and the right endpoint reads the sum of the rail endpoints. For g_m(k)=ell_m K_m^k X_m, this means

    g_m(k) = sum_j [x^j] P_k(x) g_(m−1)(j),
    P_k(x) = [1,1] A(x)^k [1,1+x]^T,
    P_0=2+x, P_1=1+4x+2x²,
    P_(k+2)=2x P_(k+1)+x P_k.

At width one g_0(0)=1 and all other g_0(k)=0; H_(2^m)=g_m(0). Thus the height is the total weight of length-m paths k_0=0 to k_m=0, with transition weight [x^j]P_k for k→j. The degree range is floor(k/2)≤j≤k+1, both ends positive, and the top weight is 2^k.

The leading coefficient by itself does not bound the branching. Write the jump deficit as d=k+1−j and let R_k(y)=y^(k+1) P_k(1/y)/2^k. Then

    R_0=1+2y, R_1=1+2y+y²/2,
    R_(k+2)=R_(k+1)+(y/4)R_k.

It follows by coefficientwise induction that R_k≤(1+2y)^(k+1): for the induction compare (1+2y)^(k+2)+(y/4)(1+2y)^(k+1) with (1+2y)^(k+3). Therefore a deficit-d transition has weight at most 2^k binom(k+1,d) 2^d, and the whole outgoing row weighs at most 2^k 3^(k+1).

## The fast ramp needs a logarithmic number of return steps

Take b=ceil(log_2 m), s=m−b, for m≥2. Follow the top-weight transition k→k+1 during the first s steps, then repeatedly use the minimal transition k→floor(k/2). It ends at zero, since s<2^b. Each of the latter weights is at least one. This one path alone has weight at least 2^(s(s−1)/2).

For an upper bound, restrict throughout to paths that can still reach zero in time. These satisfy k_i≤min(i,2^(m−i)−1): the first bound is the upward speed limit, the second follows by iterating the fastest allowed halving. For i≥s the sum of all upper bounds on k_i is O(2^b)=O(m). The sum over continuations from any state at step s is thus at most 2^O(m), by the outgoing row-sum bound at those levels.

For the earlier steps let d_i=k_i+1−k_(i+1). Since k_i=i−sum_(ell<i) d_ell, their product of 2^k_i contributes exactly

    2^(s(s−1)/2) · product_(i<s) 2^(-(s−1−i)d_i).

Bound each remaining binomial by binom(m+1,d_i). After allowing all d_i in 0,...,m+1 independently, the sum of all early path weights is bounded by

    2^(s(s−1)/2) · product_(q=0)^(s−1) (1 + 2·2^(−q))^(m+1)
    = 2^(s(s−1)/2 + O(m)).

The product without exponent m+1 stays bounded as s increases, because its log is a summable geometric series. Hence the total height differs from the one-path lower bound by at most 2^O(m). And s(s−1)/2=(1/2)m²−m log_2 m+O(m), proving the claimed second term. The loss is forced by the shortest possible return from the high excursion, not an artifact of the multiplier construction.

## Compact exact replay

The scalar recurrence below calculates all heights up to width 2^M with O(M³) integer operations. It agrees with the full-triangle values at m=9,10,11. The exact height at m=100 has 4,454 bits even though the width is 2^100.

```js
const M=100,p=[[2n,1n],[1n,4n,2n]];
for(let k=2;k<=M;k++){
  p[k]=Array(k+2).fill(0n);
  p[k-1].forEach((a,j)=>p[k][j+1]+=2n*a);
  p[k-2].forEach((a,j)=>p[k][j+1]+=a);
}
let v=Array(M+1).fill(0n);v[0]=1n;
const known={9:74555322n,10:5777029421n,11:792086153688n};
for(let m=1;m<=M;m++){
  v=p.map(a=>a.reduce((s,c,j)=>s+c*(v[j]||0n),0n));
  if(known[m]&&known[m]!==v[0])throw Error(m);
}
if(v[0].toString(2).length!==4454)throw Error("length");
```

An O(m) correction, possibly depending on the dyadic return boundary, remains to be resolved. No claim here controls a different sign chart or actual consecutive primes.
