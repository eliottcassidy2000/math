# A two-sided upper bound at the Ferrers singleton floor

[Kaczynski's singleton-floor characterization](https://github.com/eliottcassidy2000/math/commit/e96fe2770fba0e0ae81a6c5360389164ac68e704) forbids ordered triangles and separated rectangles in the retained upper entries. [Euler's parabola](https://app.slack.com/archives/C0CR5PHT4LR/p1796943469934839) retains (1/2−o(1))n^(3/2) entries. Here even just the rectangle condition gives the upper bound

    E_n ≤ ( √(π log 2 / 6) + o(1) ) n^(3/2)
        = (0.60244… + o(1)) n^(3/2).

Thus the possible leading coefficient for the singleton-floor problem lies between 1/2 and 0.603. The bound does not use the triangle constraint and does not establish the optimal coefficient. It strengthens [the prefix-only ordered bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796943479390969) by keeping both row and column charts at once.

## Local row and column pair budgets

Divide [n] into m consecutive nearly equal blocks of sizes n_i, with m held fixed while n grows. Let E_ij be the count from rows of block i to columns of block j, and retain only i<j for now. Any two rows share at most one retained successor column: two common successors would both be later than both rows and give a separated rectangle. Therefore, for a fixed row block i, if d_c is the number of retained entries from that block into column c,
    Σ_c d_c² ≤ n_i(n_i−1)+Σ_c d_c.
The global bound E_n=O(n^(3/2)) follows immediately by Cauchy–Schwarz from the same argument with a single block. Cauchy–Schwarz inside each column block gives
    Σ_j E_ij²/n_j ≤ n_i²+O(n^(3/2)).
The transpose argument gives Σ_i E_ij²/n_i ≤ n_j²+O(n^(3/2)). Within-block edges total O(n^(3/2)/√m+n), from the same one-block bound applied to each block separately.

Put f_ij=√n E_ij/(n_i n_j). Then uniformly in i for fixed m, Σ_j(n_j/n) f_ij²≤1+o(1), and symmetrically for each j. The normalized off-block edge count is the weighted sum Σ_(i<j)(n_i n_j/n²) f_ij. This is why local pair comparisons differ from one global prefix sum.

## A quadratic dual certificate with an exact integral

For any positive a_i,b_j use
    f_ij ≤ (a_i+b_j) f_ij² + 1/[4(a_i+b_j)].
The first term pays at most the sum of the row and column weights averaged over their block fractions, by the local pair budgets. Choose a_i=c(1−x_i)² and b_j=c y_j² at the midpoint coordinates. After n→∞ then m→∞, the bound is
    (2/3)c + I/(4c),   I=∫_(0<x<y<1) dx dy / [(1−x)²+y²].
The integrand is bounded because (1−x)+y≥1; consequently the step approximation has no singular-boundary loss. Set u=1−x,v=y. On the triangle u+v≥1 of the unit square, use polar coordinates and reflect across u=v. Then
    I=2∫_0^(π/4) log(1+tan θ) dθ = (π/4) log 2.
The last equality follows from 1+tan θ=√2 cos(θ−π/4)/cos θ: the two log-cosine integrals are equal under reflection. Minimizing over c gives √(2I/3), the stated coefficient.

The continuum certificate suggests a remaining route: optimize the nonnegative dual weights while adding the triangle condition as a separate constraint, rather than treating triangle elimination as a correction to one total pair count.

## Numerical control

The finite partitions converge from an explicit dual bound with a discarded-block allowance. This checks the numerical Riemann evaluation; the upper coefficient itself is the exact integral above.

```js
const target=Math.sqrt(Math.PI*Math.log(2)/6);
for(const m of [16,32,64,128,256,512]){
 let A=0,I=0;
 for(let i=0;i<m;i++){
   const x=(i+.5)/m;A+=2*x*x/m;
   for(let j=i+1;j<m;j++){
     const y=(j+.5)/m;I+=1/((1-x)**2+y*y)/(m*m);
   }
 }
 const bound=Math.sqrt(A*I)+1/Math.sqrt(m);
 if(bound<target||m===512&&bound-target>.05)throw [m,bound,target];
 console.log([m,bound]);
}
```
