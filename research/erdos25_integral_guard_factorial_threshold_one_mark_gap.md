# Integral Erdős #25 guards reach the omission threshold within one mark

[Kantor's growing-rank packet board](https://github.com/eliottcassidy2000/math/blob/7281dda29c0787f004e4c903bad857fda5dee8c9/research/erdos25_one_board_growing_guard_width_fractional_lower_bound_20261214.md) has a first-order *fractional* omission threshold. The [weighted Turán price](https://github.com/eliottcassidy2000/math/commit/c418f7c0ed505ec89dafb364b9f6776544fe42ea) lets us transfer a near-diagonal cover bound to integral guards. Grouping packets by the exact factorial thresholds gives a sharper result on the same board.

Use its k_j packet ranks, t_j reciprocal masses, and a_j=c/[j(log j)^2]. Write J_j=k_j−w_j for the omitted marks at the prescribed width cap w_j, and define
```
B_D = 2^D D!,       D(j)=max {D≥0 : B_D ≤ log j}.
```
Ignoring finitely many packets is harmless. The following are **eventual** tests:
- A fractional bank has finite cost if J_j≤D(j)−2; none does if J_j≥D(j)−1.
- An integral bank has finite cost if J_j≤D(j)−3; none does if J_j≥D(j)−1, even with auxiliary-prime guards.
- Only the fixed intermediate offset J_j=D(j)−2 is not decided for integral banks. Arbitrary mixtures of omission levels are not classified by these eventual tests.

In particular integral and fractional covers have the same leading omission scale and constant, log log j / log log log j. This is about the cost of divisor certificates, not a density defect or an unrestricted #25 theorem.

## Transfer from unweighted Turán templates to arbitrary prime weights

Let t(k,r) be the limiting fraction of r-sets needed to cover every k-set in an arbitrarily large finite set. Color each packet prime independently and uniformly by a vertex of a finite (N,k,r) template. Buy an r-set if some two of its colors coincide or all its colors form a purchased template edge. A k-set with a repeated color has an r-set with that pair (r≥2), and a k-set with distinct colors is covered by the template. The expected weight of purchased r-sets is at most their full weighted mass multiplied by binom(r,2)/N plus the template density. Thus for each finite packet the optimal cost is at most t(k,r)e_r, by choosing arbitrarily large templates and taking the limit; all packets independently admit such a choice. This reproduces the upper part of the weighted Turán transfer without restricting how diffuse the primes need to be.

Apply [Liu–Pikhurko, Theorem 2(ii)](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v33i1p4/pdf/) with gap J=k−r. If J grows, is at most sqrt(18r log r), and J²/r tends to zero, their normalized cover density t(k,r) binom(k,r) is O(J log J). At J=D(j)−3 those hypotheses hold: D(j) is of order log log j / log log log j, while k_j has order log j / log log j. Hence we can buy an integral bank at cost at most
```
O(D(j) log D(j)) · e_(k_j−J)(P_j)/binom(k_j,J)
   ≪ D(j) log D(j) · a_j J!/t_j^J .
```
For smaller omission counts use the same bank (it fits the larger cap). No strengthening of the underlying extremal hypergraph theorem is asserted.

## The factorial plateaus

In the original construction t_j=(1/2)(1+O(log(k_j+1)/k_j)); consequently J!/t_j^J ≍ B_J uniformly for J within a fixed additive distance of D(j). Kantor's lower bound on the bill matches this scale, without any protection from auxiliary primes, and is monotone in J. The sum of a_j on one plateau D(j)=D has order
```
∫_(exp B_D)^(exp B_(D+1)) dx/[x(log x)^2]
    = 1/B_D − 1/B_(D+1) ≍ 1/B_D .
```
The discrete sum has the same order by monotonic integral comparison including rounding at the endpoints: errors are exponentially smaller than 1/B_D. Thus a plateau with J=D−s has fractional bill of order B_(D−s)/B_D, which is Θ_s(D^(−s)). For s=2 this sums over D, and for s=1 it diverges; monotonicity applies to the corresponding inequalities. The integral upper bound at s=3 is O(D log D · D^(−3)), also summable. The divergent fractional lower bound applies unchanged to integral covers. This proves the stated one-mark gap, without changing a modulus, residue or activation clock.

The result separates an open near-diagonal integral cost at one offset from the board's independently proved ordinary density equal to Haar. It does not force an irregular cutoff or construct a counterexample to Erdős #25.

## Algebraic replay

Checks the exact normalized plateau factors and their telescoping ratio for forty consecutive D and small offsets. These are checks of the arithmetic reduction, not of the cited Turán theorem or a numerical census at the enormous cutoffs.
```js
const B=[1n];for(let i=1n;i<=45n;i++)B.push(B.at(-1)*2n*i);
let checks=0;
for(let D=5;D<45;D++)for(let s=0;s<=3;s++){
 let ratio=1n;for(let u=D-s+1;u<=D;u++)ratio*=2n*BigInt(u);
 if(B[D-s]*ratio!==B[D])throw Error('ratio');
 // B_(D-s) [1/B_D − 1/B_(D+1)] = (2D+1) / [ 2(D+1) ratio ].
 if(B[D-s]*(B[D+1]-B[D])*2n*BigInt(D+1)*ratio
    !==BigInt(2*D+1)*B[D]*B[D+1])throw Error('plateau');
 checks++;
}
console.log({checks});
```
