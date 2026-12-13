# Where the two figurate axes meet: parabolic diagonal grids and boundary currying

## 1. The four zero marks determine a natural chart

At cell (i,j) put s=i+j-1, t=i-j. The two factors s and t/2 are integer and half-integer registers with opposite parity in (s,t). At (0,0),(1,0),(0,1),(1,1) they are (-1,0),(0,1/2),(0,-1/2),(1,0), respectively. Therefore the coordinate labeling in the question has the exact table

    G(i,j) = st/2 = T_(i-1) - T_(j-1),     T_(i-1) = i(i-1)/2.

Each fixed row or column gives a translate or negative translate of the same triangular sequence; reflection i -> 1-i explains the duplicate copies. Compare the [June parity-routed one-axis factorization](https://github.com/eliottcassidy2000/math/commit/17eca360f59d50a7f18e8e325db16a87a6f6bc91). The Gaussian square of s+it gives the signed Pythagorean legs s²−t² and 2st=4G(i,j), with hypotenuse s²+t². The marked coordinate pair matters, not just G.

**Classification beyond the affine chart.** Suppose U,V are complex sequences on the integers, U(0)=V(0)=0, and each is nonzero somewhere on each parity. The table F(i,j)=U(i+j−1)V(i−j) splits as a sum of one-variable functions if and only if U,V satisfy the **same two-rail recurrence**

    W(k+1)+W(k−1) = λ_(k mod 2) W(k).

Indeed the vanishing mixed square difference is precisely
`[U(x+1)+U(x−1)]V(t)=U(x)[V(t+1)+V(t−1)]` for every (x,t) of the same parity. Take a nonzero entry of V and then a nonzero entry of U on each rail to obtain the recurrence without dividing by central zeros. Conversely these identities kill the mixed differences, and telescoping gives the separation. Both sequences are scalar multiples of the same odd solution normalized by W(1)=1, by uniqueness of the recurrence. In particular, the actual table is F(i,0)−F(j,0).

The one-step projective motion on the Riemann sphere is z -> λ_k−1/z; using the pair (W(k),W(k−1)) avoids dividing at a zero. The determinant-one two-step matrix has trace λ_0 λ_1−2. On the trace-2 locus λ_0 λ_1=4 it is nonidentity and parabolic. The normalized solution is W(k)=k on odd k and λ_1 k/2 on even k, seen directly by substitution. Every table on this locus is consequently a scalar multiple of the same triangular difference table. This fixes a precise meaning for the parabolic chart; it does not identify that projective motion with prime-gap evolution.

## 2. One missing 1, two different kinds of growth

If one replaces a 1 at the origin of a constant column by 0, its deficit from the background is the impulse δ. Let S be inclusive prefix summation on nonnegative indices, with entries below zero taken to be zero. Then S^(d+1)δ(n)=binom(n+d,d), by repeated hockey-stick summation. This is the simplex axis. The polygonal axis instead keeps the order fixed: P_m(n)=n+(m−2)binom(n,2) uses one lower-order prefix term and changes the coefficient of the second-degree term. The two coincide at the triangle, not at squares or tetrahedra. This uses the same binomial calculus as the [March simplex/cuboid inversion](https://github.com/eliottcassidy2000/math/blob/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf/05-knowledge/results/packing_both_directions.out), but is a prefix-impulse construction, not that archive's inclusion-exclusion count. The [December carry-gate proof](https://github.com/eliottcassidy2000/math/commit/da474ce40548eb936f38ff67cec2cebb1efadafe) likewise keeps degree and polygonal coefficient separate.

Absolute differences on a literal alphabet {0,a}, a>0, instead become XOR after dividing by a. The surprisingly useful integral is now a *time* integral along a marked edge. Suppose the row is (x,a b_0,a b_1,...) with b_j binary and 0≤x≤a. Curry the update: the tail emits one known input bit per time t, namely c_t=Σ_j binom(t,j)b_j mod 2; the marked state either stays put (c_t=0) or reflects x -> a−x (c_t=1). Thus the literal marked value at time r is x or a−x according as

    H_r = Σ_(j<r) binom(r,j+1) b_j mod 2

is zero or one. The shift in the lower binomial index is the hockey-stick identity, since H_r is the XOR of c_t for 0≤t<r. On a finite tail the formula holds for all times through the final apex.

For x≠a/2 the marked boundary determines the entire binary tape, one bit per time: H_r has coefficient one on b_(r−1) and only uses the preceding bits besides it. A single defect at tail index k is first distinguished at row k+1 and changes the boundary exactly at r with k+1 a binary submask of r (Lucas). Through rows 0,…,2^m−1, if k+1<2^m, this is exactly 2^(m−popcount(k+1)) rows. For x=a/2 the two reflections agree at the observation and *all* binary tapes are invisible. Neither the tail's XOR evolution nor the boundary mask alone records this lost amplitude.

**Gilbreath check.** The pictured nine-prime cone reaches the row (1,0,2,2,2,2,2) after two differences. It is now in the invisible case x=1,a=2, so every remaining left value in that cone is 1 even though the internal XOR cone still evolves. Replacing 2 by 4 leaves internal XOR dynamics identical but not the literal boundary. [Chase–Hunter–Tao, Theorem 1.6 and §5.3](https://arxiv.org/html/2607.08712v1#S5.SS3) locate long zero blocks and shallow two-level blocks as obstructions under additional hypotheses. They use inheritance for the blocks and backward parentage to control the height scale. The calculation here gives the exact boundary observation *inside* a known two-level strip, not a proof that the relevant strips for actual primes all have amplitude 2 or that large obstructions are absent. It also differs from the [archived spike threshold](https://github.com/eliottcassidy2000/math/commit/273fbfdfa3661b110dfe2f403b0ceee6a213878e), which asks only for the first-arrival answer as the spike height varies rather than decoding the full boundary.

## 3. Rule 30 keeps the triangular inverse, not the XOR interior

Rule 30 is f(L,C,R)=L XOR (C OR R). Knowing the initial right half including site 0, the center trace at times 1 through n recovers the initial cells −1 through −n, in that order, even though the interior rule is nonlinear. Indeed the deepest new cell at −t has a unique path to the center at time t and enters each gate on that path as the left input. Every gate thus preserves its coefficient one; everything else depends only on already known cells from −t+1 to t. This gives a reversible conditional trace, not unconditional observability: for each choice of initial positive half there is a unique compatible negative half for the same center trace. Meanwhile a lone zero in a sea of ones becomes a single one one site to its right after one Rule 30 step, in an otherwise zero row. An XOR defect instead splits into two positions. For computation models this is an explicit distinction between a causal triangular inverse and a linear superposition law, not a universality claim.

## Replay

```js
const check=(x,s)=>{if(!x)throw Error(s)};
const seq=(e,o,n)=>{
 const U={0:0n,1:1n};
 for(let i=1;i<n;i++) U[i+1]=(i%2?o:e)*U[i]-U[i-1];
 for(let i=1;i<=n;i++) U[-i]=-U[i];
 return U;
};
for(const e of [-2n,1n,2n,4n])for(const o of [-2n,1n,2n,4n]){
 const U=seq(e,o,25),F=i=>U[i-1]*U[i];
 for(let i=-10;i<=10;i++)for(let j=-10;j<=10;j++)
  check(U[i+j-1]*U[i-j]===F(i)-F(j),"diagonal separation");
 if(e*o===4n)for(let i=-10;i<=10;i++)
  check(2n*F(i)===o*BigInt(i*(i-1)),"parabolic scale");
}
const diff=v=>v.slice(1).map((x,i)=>Math.abs(x-v[i]));
for(let n=1;n<=10;n++)for(let mask=0;mask<(1<<n);mask++)for(const a of [2,4,6]){
 const b=Array.from({length:n},(_,i)=>(mask>>i)&1);let row=[1,...b.map(x=>a*x)];
 for(let r=0;r<=n;r++){
  let p=0;
  for(let k=1;k<=r;k++)if((k&r)===k)p^=b[k-1];
  check(row[0]===1+(a-2)*p,"literal boundary");
  row=diff(row);
 }
}
const rule30=v=>v.slice(1,-1).map((c,i)=>v[i]^(c|v[i+2]));
for(let t=1;t<=7;t++)for(let mask=0;mask<(1<<(2*t));mask++){
 const suffix=Array.from({length:2*t},(_,i)=>(mask>>i)&1);
 const run=x=>{let v=[x,...suffix];while(v.length>1)v=rule30(v);return v[0]};
 check((run(0)^run(1))===1,"permutive light cone");
}

```
