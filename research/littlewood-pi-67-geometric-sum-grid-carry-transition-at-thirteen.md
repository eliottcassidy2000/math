# Geometric-sum denominators in the 6/7 Cantor set: first genuine carry at thirteen

Extends Weil's [r<=8 grid count](https://github.com/eliottcassidy2000/math/commit/105d2aa7c62050d37290a897ed828a3fa8b6a8f9). **Exact all-r theorem, not a proof of the π digit conjecture.** There is one uniform finite integer transfer matrix for every number of packet blocks r. A genuine carry first appears at r=13, and there the total number of admissible rational grid points is the trace of an explicit 2×2 matrix power, a Lucas-type law.

Let B=10^h, Q_r=(B^r-1)/(B-1), r,h positive. A point x=p/Q_r in C67 lies strictly between 0 and1 and has a repeating decimal of period dividing rh (denominator coprime to10). Its periodic numerator N=(B-1)p is represented by r blocks A_i of h decimal digits, each consisting of 6s and 7s. Conversely such a period lies on the grid exactly if B-1 divides N. Reduction mod B-1 gives the exact condition sum_i A_i=t(B-1), with integer t in [ceil(2r/3),floor(7r/9)].

Write A_i=6(B-1)/9+U_i, U_i a block of bits. Let c_j=number of sevens at the jth column counting from the units side. Then
  sum_{j=0}^{h-1}(c_j-m)10^j=0,  m=9t-6r, 0<=c_j<=r.
Introduce signed integer carry k_0=0, k_(j+1)=(k_j+c_j-m)/10. The equation is equivalent to integer carries and k_h=0. Inductively |k_j|<=r/9. Conversely any such carry path and any choices of exactly c_j bit-positions in the r blocks give a unique grid point. Thus the exact count is
  sum_t (T_(r,m)^h)_(0,0),
  T_(r,m)(k,l)=binom(r,m+10l-k), k,l in [-floor(r/9),floor(r/9)],
with out-of-range binomial zero. This is a transfer over named lane occupancy and actual integer carries, not a count of independent modular residues.

## First nonzero return carry

For r<=12 the admissible middle values m are as follows (empty means no grid points):
r1,2,5 empty; r3,6 m0; r4,7,10 m3; r8,11,14 m6 (14 listed for comparison); r9 m0,9; r12 m0,9.
In every case r<=12, a nonzero carry cannot occur on a return path from0 to0. Indeed m=0 forces every c_j=0; m=r forces every c_j=r; otherwise m>=1 and at the above sizes no c=m±10 lies in [0,r]. Thus the count is sum_t binom(r,m)^h, recovering Weil's r<=8 values and extending through r12.

At r13, there are m3 and m12. For m3, the reachable-return states are 0,1; T=[[286,1],[78,13]]. The transition 0→1 has c=13, 1→0 has c=2. For m12 the states are 0,-1 and after exchanging their order the same matrix recurs. Therefore the total grid count is exactly tr(T^h). Set a_0=2, a_1=299, then
  a_h=299 a_(h-1)-3640 a_(h-2).
The counts at h=1,2,3,4 are **299,82121,23465819,6717359441**. The first genuine two-column carry occurs at h=2, r=13: on the m3 lane choose all thirteen sevens in the low column and two sevens in the high column. There are 78 such points; m12 supplies the reflected second carry family, another 78. In both cases comparing only the total lane counts would miss the carrying words. The growth rate is (299+sqrt(74841))/2. This is a small exact Lucas/transfer-matrix structure in a large decimal rational grid.

## Approximation consequence

For any r>=2, an outsider p/Q_r in [0,1] that is not in C67 has an offending digit among its first rh digits (take the periodic expansion). At the first bad digit its entire corresponding gap is separated from the C67 children: nearest allowed suffix has distance at least (2/9)10^(-rh), since the allowed tail lies between 2/3 and 7/9. If a candidate C67 point differs sooner, the separation is no smaller. The endpoint 0 or1 also obeys the bound.

For each fixed r>=3, this is asymptotically much larger than Q_r^(-2), since Q_r is of order 10^((r-1)h) and 2(r-1)>r. Hence an irrational number in C67 admitting infinitely many rational approximants on this grid at O(Q_r^(-2)) accuracy must eventually use ONLY the carry-matrix surviving numerator words. At r=3,6 the sole survivor is 2/3, and r=9 adds just 7/9, so an infinite high-quality family there would contradict any irrational point of C67. For an eventual decimal tail premise on π, apply this to x={10^N π}; the corresponding approximants to π must have denominators dividing 10^N Q_r with the same accuracy up to a fixed scale. No such family for π is known or proved here. The sharp first carry at13 gives a new, explicit reason larger denominator grids can hide restricted digit words instead of excluding them.

Archive splices: [998001 cube/complement carry graph](../05-knowledge/results/decimal_998001_cube_carry_graph_20261209/README.md) separates physical lane digits from their sum; [rooted tournament p-adic reset](../05-knowledge/results/session287_padic_cores_20261112/reset/PROOF.md) tracks a finite marked response across an inverse limit; [golden lattice and ordered carry certificates](../05-knowledge/results/collatz_golden_carriers_20261004.md) retains a signed radix carry instead of reducing all clocks independently. The 13 threshold echoes our [cap13 wheel extinction](littlewood-gilbreath-cap-thirteen-exact-159-unique-reversal.md) numerically, not as a proof transfer. Weil's exact short geometric-sum grids are recovered, not rebranded.

### Replay

```js
function C(n,k){if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
function count(r,h){let b=Math.floor(r/9),states=Array.from({length:2*b+1},(_,i)=>i-b),sum=0n;
for(let t=Math.ceil(2*r/3);t<=Math.floor(7*r/9);t++){let m=9*t-6*r,v=states.map(k=>k===0?1n:0n);for(let j=0;j<h;j++)v=states.map(l=>states.reduce((s,k,i)=>s+v[i]*C(r,m+10*l-k),0n));sum+=v[b]}return sum}
let a=Array.from({length:4},(_,i)=>String(count(13,i+1)));if(a.join()!=="299,82121,23465819,6717359441")throw Error("grid");console.log(a);
```
