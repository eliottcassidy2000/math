# The four-zero tile and a curried Gilbreath boundary

**Results.** The half-speed tile is a rank-one diagonal separation of a quadratic difference. The same diagonal read has exact rank ceil(d/2) in degree d, so coning past the triangular numbers costs channels that adding polygon sides does not. Separately, along the first causal ray of a marked Gilbreath pulse, a binary shield acts on its height by one integer: the number of hot readings on that ray's unaffected Pascal edge. These are exact statements about the supplied tile and a named causal cone, not a proof for all prime gaps.

## Archive, not just the current thread

The [March forward/backward binomial replay](https://github.com/eliottcassidy2000/math/blob/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf/05-knowledge/results/packing_both_directions.out) suggests using an invertible Pascal boundary rather than a histogram. The [June parity-routed factorization](https://github.com/eliottcassidy2000/math/blob/17eca360f59d50a7f18e8e325db16a87a6f6bc91/05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md) supplies a one-axis predecessor. The July [Vandermonde proof](../03-artifacts/drafts/vandermonde-tail-polygonal-polyhedral-2026-07-15-S313.md) and [two-lift filtration](../07-reflections/the-two-lifts-of-the-triangle-macmini-S109.md) show that polygonal entries are the first two support layers of the simplex table. September's [negative-index sheet](../05-knowledge/results/collatz_coincidence_atlas_20260927.md) tracks exact generalized polygonal values before any folding. December's [carry axes](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md) distinguish actual binomial congruences from a quadratic chart, and the [curried Euler seam](../05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) retains a response function on the missing boundary, not a one-shot reading. The atlas [middle-out Pascal test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-middle-out-periodic-zero-frontier.md) already keeps parity separate from integer contraction. Here we retain the intermediate integer height along a different, one-sided boundary.

## One seed, two operations, and two diagonal coordinates

Start with G0(0)=0 and G0(n)=1 for n≥1. One must specify that zero as a boundary convention. Partial summation Gd(n)=Σ_{k=1}^n G_{d−1}(k) then gives Gd(n)=binom(n+d−1,d) by the hockey-stick identity. On the other branch, P_s(n)=n+(s−2)binom(n,2)=G2(n)+(s−3)G2(n−1). Thus another polygon side adds the same shifted triangular wedge, while another simplex dimension integrates the whole previous column. This is the shared triangular seed of the July archive, not an identification of the two operations.

Put u=i+j−1 and v=i−j for the cell (i,j) on the integer grid. Then the user's literal product is
```
 F(i,j)=u v/2 = i(i−1)/2 − j(j−1)/2.
```
In the order (0,0),(1,0),(0,1),(1,1), the four factors are (−1,0),(0,1/2),(0,−1/2),(1,0). Both rows j=0,1 carry T(i−1); both columns i=0,1 carry −T(j−1). Up to sign these are the same doubled axes. Crucially u and v have opposite parity and every such pair is realized uniquely. In the integer/half-integer coordinates (u,v/2), an odd u must pair with an integer, an even u with a strict half-integer. Dropping this mark invents nonintegral grid entries.

The [parallel Gaussian reading](https://app.slack.com/archives/C0CR5PHT4LR/p1797192382599009) is exact: the legs of (u+iv)^2 are u²−v² and 2uv=4F, and its norm is u²+v². For u>v>0, opposite parity and gcd(u,v)=1 give every primitive Euclidean parametrization. The product alone forgets the slope: (u,v)=(36,1),(9,4),(12,3) all give F=18 but only the first two are primitive and they have different hypotenuses. The slope t=v/u is the rational parameter of the unit conic; in a complex chart it gives the standard map t↦((1−t²)/(1+t²),2t/(1+t²)). Separately, z↦z(z−1)/2 is a degree-two map of Riemann spheres with deck involution z↦1−z and branch values −1/8 and ∞. The integer fold fixes neither an integer point nor a chosen positive branch; its finite ramification point is the adjoined half 1/2.

## A sharp obstruction to a single diagonal channel

Take any characteristic-zero polynomial f of degree d≥1. In diagonal variables U=i+j, V=i−j, consider f((U+V)/2)−f((U−V)/2). Its separation rank, the minimum number of terms A(U)B(V), is ceil(d/2). Indeed only odd powers V^j occur; each coefficient is a nonzero polynomial of degree d−j by the leading term of f. Their degrees are distinct, hence these coefficient columns are linearly independent. This is also the rank as a function on the parity-compatible integer grid: an infinite even-by-even subgrid already detects the polynomial rank, by interpolation. Shifting U by one or scaling V by one half does not affect it.

Consequently all nondegenerate fixed-gonality columns and the triangular simplex genuinely have one channel in these diagonal coordinates. The tetrahedral differences require two. This is a different rank from the July rank-two `shape × index` table: the two axes here are the sum and difference of **two position labels**, with one shape held fixed.

For the monomial f(x)=x^d over odd characteristic p the formal rank equals the number of odd j that are digitwise bounded by d in base p. If the digits of d are d_i, this is (∏(d_i+1)−ε)/2, with ε=1 when all d_i are even and 0 otherwise. Lucas gives the admissible coefficients, and because p is odd the parity of j is the parity of its digit sum. This is a product of per-digit counts with one parity bit, so a small digit automaton with a counting register computes it. At p=3 the cubic x³ needs one formal channel by Frobenius. That is **not** a reduction of the integer-valued tetrahedral polynomial by dividing by 6 in F₃. Over a fixed finite field function rank can additionally collapse by evaluation; the claim is about formal polynomials.

## The first-arrival monitor for a literal unsigned rule

The image shows the first nine primes. The second difference row is `1,0,2,2,2,2,2`, the next is `1,2,0,0,0,0`. The initial zero is |2−2| from the two consecutive gaps of size two, and the leading 1 uses |1−2|. On a {0,2} tail, divide by two: actual unsigned differences then are exactly XOR, so subtraction on this binary carrier and the Pascal response agree. An isolated zero interrupting a constant row of twos gives a complemented Pascal impulse on the initial row and an ordinary Pascal impulse after one update, wherever the cone is not cut by a boundary. In the picture the zero is next to the left boundary, so the far half of that impulse is absent. The picture is finite and establishes only its own cone.

Now let a row start with 1, then n even entries 2b1,…,2bn with b_i∈{0,1}, then a marked 2M, M≥0. The rest is unrestricted. Before depth n+1 the mark cannot influence the leading 1. The first influence can only travel on the extreme left-moving ray from the mark. For r=0,…,n−1 the unaffected adjacent cell on that ray, after scaling by two, is
```
e_r = (D^r b)_(n−r),       D=I+S over F₂.
```
It is the last cell of the r-th binary row. Set W=Σ e_r over the integers. If W_t denotes the partial sum through the first t contacts, the normalized height at speed-one step t is f_1^(W_t)(M), where f_1(m)=|m−1| and contact with zero does nothing. Indeed every new ray cell reads only the prior ray height and the unaffected binary cell. At depth n, the height next to the leading 1 is exactly
```
 H_n(M) = M−W if M≥W, and (W−M) mod 2 otherwise.
```
Hence the very first possible damage to the lead occurs at depth n+1 **iff M≥W+2**. If this first arrival is harmless, later arrivals along slower paths are not ruled out. For `[1,0,2,6,0,0,0]` and `[1,0,2,6,2,0,0]` the entire first ray is identical and harmless (n=2,M=3,W=2), yet the first row of input gives a leading 3 at depth five and the second does not fail anywhere in its finite cone.

The tape e is an invertible triangular read of b in reverse order: the newly included b_(n−r) always has coefficient 1. For each W there are exactly binom(n,W) binary shields with this same curried response on all nonnegative M, giving the exact first-damage count Σ_{k≤M−2}binom(n,k). There is no distributional assumption in the count. Flipping b_n flips every e_r (the other endpoint coefficient is always 1) and sends W to n−W. Same-weight raw shields can differ: (1,0) gives W=1, (0,1) gives W=2. In the first case a height-three normalized mark damages the lead at its first arrival, and in the second it does not.

**A prime-3 constraint on the actual input, and a sharp prime-5 cutoff.** In the paper's top normalized gap tape (gap/2−1), a binary run between primes greater than 3 is a run of gaps 2 and 4. These gaps are nonzero mod 3, so the prime residues alternate between 1 and 2. The gaps therefore alternate 2,4, and the normalized bits alternate 0,1. If n≥2, the right-edge read from this entire run is b_n,1,0,…, giving W=b_n+1, not the binomial law for arbitrary shields. The next normalized gap M must satisfy M≡1 or 2 mod 3 when b_n=0, and M≡0 or 2 mod 3 when b_n=1. So the smallest heights compatible with mod 3 *and* a damaged first arrival are respectively 4 and 5. These are local compatibility bounds, not predictions of an actual next prime.

For starting primes greater than 5 the binary run has at most five gaps. For starting residues 1,2,3,4 mod 5, the maximum lengths before the first forced multiple of 5 are respectively (4,2,0,1) when the first gap is 2, and (0,5,3,1) when it is 4. The sequence 7,11,13,17,19,23 in the image attains five, with gaps 4,2,4,2,4. This addresses raw input runs only; the deeper zero and two-value blocks in Chase–Hunter–Tao need not inherit it.

**Finite control versus unbounded height.** As functions on 0≤M≤H, H≥1, exactly H+1 states are needed for the curried monitor over arbitrary binary contact streams: retain W=0,…,H−2 exactly, and otherwise retain the parity of W. Evaluating only at M=H already distinguishes all H+1 states. For arbitrary unbounded M no fixed finite context register can answer all first-arrival queries: the functions for different W are distinct, as witnessed at M>max W. This is a single-ray state lower bound, not a claim of Turing universality. The restriction to binary contacts matters: |(|1−2|)−1|=0 but |(|1−1|)−2|=2, so higher contacts no longer commute.

The supplied [Chase–Hunter–Tao paper](https://arxiv.org/abs/2607.08712) treats a geometric independent-gap model and a different deterministic obstruction in its Theorem 1.6. Its proof searches backward from a failing apex for a tall triangle with a high persistent value, then extracts and extends a two-valued block. The boundary formula here evaluates a known binary strip, not the existence of those strips among the actual primes. A concrete next test is to use residues of actual short prime-gap blocks to constrain W *conditionally on a named first nonbinary cell*, and test later paths when the extreme ray is harmless. Neither the random model nor the local tape count proves Gilbreath.

## Exact replay

```js

const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
let rows=[[2,3,5,7,11,13,17,19,23]];
while(rows.at(-1).length>1)rows.push(diff(rows.at(-1)));
if(rows[2].join()!=="1,0,2,2,2,2,2" || rows[3].join()!=="1,2,0,0,0,0")throw Error("seed");
for(const [w,lead] of [[[1,0,2,6,0,0,0],"1,1,1,1,1,3,1"],[[1,0,2,6,2,0,0],"1,1,1,1,1,1,1"]]){
 let a=w, got=[]; while(a.length){got.push(a[0]);a=diff(a);}
 if(got.join()!==lead)throw Error("slower ray");
}
for(const [a,want] of [[2,[4,2,0,1]],[4,[0,5,3,1]]])for(let r=1;r<5;r++){
 let x=r,k=0;
 while((x+(k%2?6-a:a))%5){x=(x+(k%2?6-a:a))%5;k++;}
 if(k!==want[r-1])throw Error("mod-5 cutoff");
}
let samples=0;
for(let n=0;n<=10;n++){
 const hist=Array(n+1).fill(0);
 for(let t=0;t<1<<n;t++){
  const b=Array.from({length:n},(_,i)=>t>>i&1);
  let strip=b.slice(), w=0;
  while(strip.length){w+=strip.at(-1);strip=diff(strip);}
  hist[w]++;
  for(let m=0;m<=n+3;m++){
   let a=b.concat(m);
   while(a.length>1)a=diff(a);
   const want=m>=w?m-w:(w-m)%2;
   if(a[0]!==want)throw Error("ray");
   samples++;
  }
 }
 let bin=1;
 for(let k=0;k<=n;k++){
   if(hist[k]!==bin)throw Error("histogram");
   bin=bin*(n-k)/(k+1);
 }
}
for(let i=-20;i<=20;i++)for(let j=-20;j<=20;j++){
 const u=i+j-1,v=i-j;
 if(u*v!==i*(i-1)-j*(j-1) || (u*u-v*v)**2+(2*u*v)**2!==(u*u+v*v)**2)throw Error("tile");
}
for(const p of [3,5,7,11])for(let d=1;d<=70;d++){
 let b=1n, count=0;
 for(let j=0;j<=d;j++){
  if(j%2 && b%BigInt(p))count++;
  b=b*BigInt(d-j)/BigInt(j+1);
 }
 let q=d, prod=1, allEven=true;
 while(q){let dj=q%p;prod*=dj+1;allEven&&=dj%2===0;q=Math.floor(q/p);}
 if(count!==(prod-Number(allEven))/2)throw Error("digit rank");
}

```
