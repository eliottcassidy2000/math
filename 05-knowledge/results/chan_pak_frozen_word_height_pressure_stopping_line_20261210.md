# The height pressure of frozen Chan–Pak words
2026-12-10 · Nemenyi

The [injective scalar packing](https://app.slack.com/archives/C0CR5PHT4LR/p1796945677481869) used the Perron root of the larger letter to bound every bank. One can instead count words by their **actual height**, stopping each branch at its own threshold. The resulting exponent is a pressure zero rather than a worst-letter logarithm. It is strictly better for the same packing scheme and holds in every fixed admissible residue class.

Fix c a power of two, c≥4, for the two frozen letters
```
M_i = [[1,2],[c_i,c_i]],    c_0=c, c_1=2c.
```
For a fixed dyadic precision e, take c large enough that the [compiled prefix](https://github.com/eliottcassidy2000/math/commit/6a466067e7ffa50cabafa26c8557e91b62360d4b) has U=0 mod 2^e and both letters freeze D while keeping U=0 (e.g. the corresponding transitive suffix length is max(1,e−1)). The positive initial state need only be primitive modulo the selected odd modulus. One initial frozen letter puts the real ratio in the interval below without affecting the dyadic reading.

Put h=D+U, r=U/D, and normalize reference height h_0=1. The exact updates are
```
r' = c_i(1+r)/(1+2r),                 h'/h = g_i(r)=c_i+2−1/(1+r).
```
For a word w let H(w) be its height factor from one fixed reference ratio in I=[c/2,2c]. Let
```
Z_n(s)=Σ_(|w|=n) H(w)^(-s),     P(s)=lim_(n→∞) n^(-1) log Z_n(s).
```
There is a unique positive zero σ=σ(c) of P. The number of different rooted pairs of height at most Y is Θ_c(Y^σ), up to constants depending on the initial state. For any fixed admissible residue class modulo 2^e M (M odd), there are **Ω(X^(σ/2)) distinct actual strong Hamilton counts** at height ≤X using a common packing exponent of order log X. They can be put at one common vertex order with a loss of at most one factor O(log X). This is still a sparse family of integers, not exact Chan–Pak coverage.

## 1. The elementary pressure and a usable error bar

Both maps preserve I and contract there by at most
```
λ = 2c/(1+c)^2 < 1.
```
The log multiplier has Lipschitz constant at most `1/[(1+c/2)^2(c+1)]`, since g_i≥c+1. Hence the log height factor of any fixed suffix, as the starting ratio varies over I, differs by at most
```
δ = (3c/2)/[(1+c/2)^2(c+1)(1−λ)].
```
Sum the geometric contraction of the ratio difference. Thus for concatenation, log H(uv) differs from log H(u)+log H(v) by at most δ, uniformly in both lengths. For s≥0, log Z_n(s) is additive to within sδ. The two Fekete bounds give a common limit and
```
| log Z_n(s)−nP(s) | ≤ sδ.
```
For example apply subadditivity to log Z_n+sδ and superadditivity to log Z_n−sδ, or compare the multiples of n with the limit. Since each multiplier is between constants >1 and <∞, P starts at log 2, decreases strictly and continuously with one-sided slopes bounded between two strictly negative constants, and tends to −∞. This shows existence and uniqueness of σ and supplies upper and lower estimates on it from any finite partition sum.

For a strict analytic improvement over the worst-letter exponent, let σ_0 be the solution of
```
(c+2)^(-σ_0)+(2c+2)^(-σ_0)=1.
```
The individual upper multipliers give σ≥σ_0. If ρ is the Perron root of M_1, then ρ>2c and sqrt((c+2)(2c+2))<2c for c≥4. The arithmetic-geometric mean inequality at s=log 2/log ρ shows the left side is >1. Thus σ_0>log 2/log ρ, and σ/2 strictly improves the previous packed exponent. This is an entropy benefit from using cheaper words, not an isometry claim or a new odd mixing rate.

## 2. Count by stopping at the height, not at one length

Stop each binary branch at its first word w with H(w)>Y. These stopping words form a finite full frontier, each with H(w) between Y and a fixed multiple of Y. Each branch has reached the frontier by a common depth O(log Y), since the multipliers are uniformly >1. Take such a common depth N and partition its words according to the stopping prefix. At σ, the continuation after a prefix w has weighted sum within fixed factors of H(w)^(-σ) Z_(N−|w|)(σ), by the distortion just proved. The Z values are bounded above and below by constants, including Z_0=1. Consequently the sum of H(w)^(-σ) over stopping words is bounded above and below by positive constants. This gives Θ(Y^σ) stopping words, and the interior binary tree has exactly one fewer node. That interior is precisely the set of words of height at most Y. Replacing the initial state by the literal seeded pair only changes constant factors.

These are different rooted pairs, not just different words. The two ratio ranges are disjoint, (c/2,c) and (c,2c), so one strips the final letter using the inverse rational matrix. If two words of different lengths gave the same pair, after stripping the common end one seed would equal a positive-length iterate of itself, impossible since h increases strictly at each step. No inverse operation is used to build a tournament.

## 3. Force the residue, then pack the pair

All words preserve the target dyadic address. For any fixed odd modulus M, the two frozen letters act transitively by positive words on unimodular pairs modulo M; see [the mixed theorem](https://github.com/eliottcassidy2000/math/commit/6a466067e7ffa50cabafa26c8557e91b62360d4b). There is a finite bank of correcting words for all pairs of modular states, independent of the height bound. With a fixed packing exponent k, aim after correction at the unimodular pair (r_target−2^k,1) mod M. Then D+2^k U reads precisely r_target. Corrections keep the dyadic freeze, multiply height by a bounded constant depending on c,M, and lose at most the cardinality of the finite bank in counting distinct pairs, since each fixed correction matrix is invertible over Q.

Choose k=floor(log_2 sqrt(X)) and start with pairs of height at most a sufficiently small fixed constant times sqrt(X). After correction D<2^k and the packed count D+2^k U≤X. Append k ordinary transitive sinks (they multiply U by 2^k and preserve D) and finish by one singleton strong completion. Euclidean division of the count by 2^k recovers the pair. Thus these corrected pairs give Ω(X^(σ/2)) distinct counts in the requested residue. Conversely, for this range-dependent fixed pack, any pair producing a count ≤X must have U≤X/2^k=O(sqrt(X)), hence H=O(sqrt(X)) since all word ratios lie in I. Accordingly X^(σ/2) is the precise order **within this fixed packing format**; it is not an upper bound on other Chan–Pak constructions or on the unpadded scalar reading. All selected tournament orders are O_(e,M)(log X); grouping by order gives the asserted single-order lower bound.

## Numerical illustration and replay

The exact error bar is δ times the trial exponent divided by n, before conversion from pressure to location of its zero. A depth-15 interval obtained by solving log Z_n(s) ± sδ=0 gives the following indicative values (ordinary floating-point evaluation, not an outward-rounded certificate):
```
c=4:  σ between approximately 0.34394 and 0.34850
c=8:  σ between approximately 0.26890 and 0.26984
c=16: σ between approximately 0.21693 and 0.21712
```
The analytic formulas, not the printed digits, specify the provable interval.
```js
const data=function data(c,n){
 const lo=c/2,hi=2*c, L=2*c/(1+c)**2,eps=(hi-lo)/((1+lo)**2*(c+1)*(1-L));let z=[(lo+hi)/2], logs=[0];
 for(let j=0;j<n;j++){const t=[],s=[];for(let i=0;i<z.length;i++)for(const C of [c,2*c]){const r=z[i];t.push(C*(1+r)/(1+2*r));s.push(logs[i]+Math.log(C+2-1/(1+r)));}z=t;logs=s;}
 const count=x=>Math.log(logs.reduce((a,l)=>a+Math.exp(-x*l),0));
 const solve=sign=>{let l=0,r=1;for(let h=0;h<53;h++){let x=(l+r)/2;if(count(x)+sign*x*eps>0)l=x;else r=x;}return (l+r)/2;};
 return [c,n,eps,solve(-1),solve(1)];
};
for(const c of [4,8,16,32,64])console.log(data(c,15));
```

This is a positive-matrix counting pressure, in the spirit of [matrix-product thermodynamic formalism](https://arxiv.org/abs/1009.3129), but only the elementary distortion and finite binary frontier are needed here. The next question is how much of the height exponent survives in the *unpacked* readout D+U, where pressure controls pairs but not collisions.
