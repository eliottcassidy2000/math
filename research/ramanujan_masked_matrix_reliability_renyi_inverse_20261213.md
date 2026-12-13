# The masked-matrix precision curve is an invertible Rényi window

Use the [marked block reliability curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2) on the unit equilateral three-site placement. A rectangular block has squared norm mass m_i=j u_i v_i and weight w_i=log₂ m_i. Write M=∑m_i, p_i=m_i/M, Δ=3/2, and let H_q be Rényi entropy in bits, with Shannon at q=1.

**Exact dictionary.** At fixed M, the whole precision curve and H_q(p) on 2/3≤q≤1 determine one another. Pointwise order of whole precision curves is equivalent to pointwise order of the entropies on precisely that interval. Equality recovers the multiset of marked block areas (if j is known), but does not recover the two individual dimensions or registration labels.

## Inverse convex maps, not just a one-way bound

The finite [two-error spectral theorem](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269ca/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L305) concerns products of shared indices. The reliability result obtains the disjoint block law by restricting to one type and using additivity; here we work within that stated law, not a global two-error or trace theorem. With f running over block frequencies, put
`
F(f)=∑ f_i w_i + Δ H(f)=log₂ M+(Δ−1)H(f)−D₂(f||p).
R(η)=max{ F(f): D₂(f||p)≤2η }.
`
For λ≥0 define J(λ)=sup_{η≥0}[R(η)−2λη]. For λ≥0, on interchanging the two suprema the best penalty for a given f is attained at η=D₂(f||p)/2. The Gibbs variational calculation therefore gives
`
J(λ)=max_f [F(f)−λD₂(f||p)]
     =log₂ M+(Δ+λ)log₂∑ p_i^q
     =log₂ M+(Δ−1)H_q(p),   q=(1+λ)/(Δ+λ).
`
The optimizer has f_i proportional to p_i^q. Conversely R(η)=inf_{λ≥0}[J(λ)+2λη]. For η>0 this is the usual supporting multiplier under the divergence bound (or the explicit tilt); for η=0 take λ→∞, which gives R(0)=log₂M+(Δ−1)H(p). The two order-preserving envelope maps prove the order equivalence. For strict entropy order throughout the window including q=1, the corresponding rates are strictly ordered for all η: at η>0 evaluate the smaller objective at a finite minimizing multiplier for the larger one, and at zero use Shannon.

This singles out the Rényi window [2/3,1]. The [moment-matched Rényi crossings](https://github.com/eliottcassidy2000/math/commit/2c87e2b38434ec9c0b7ebf31a90f0a5046028cee) outside it need not cause any crossing of precision curves.

## What can be reconstructed

Knowing M and the entire curve gives ∑p_i^q on a real interval. This finite exponential sum uniquely recovers the distinct p_i and their multiplicities. More constructively, if at most K distinct p_i are present, choose 2K equally spaced orders in [2/3,1], with last order 1. The last sample is free because ∑p_i=1. The **other 2K−1 conjugate samples** suffice, not necessarily 2K−1 point evaluations of R. For q_j=q_0+jh write the samples as ∑ A_i z_i^j, where z_i=p_i^h and A_i=multiplicity_i·p_i^q₀. The K×K Hankel matrix has rank equal to the number of distinct atoms, by Vandermonde factorization with positive A_i. The associated recurrence yields ∏(X−z_i); a Vandermonde solve gives A_i, and hence the multiplicities. This is noiseless identifiability, not a conditioning guarantee.

Calibration by M matters. Without it two curves are equal exactly when their block laws differ by common replication and scaling: for some c>0, all distinct probabilities in the first are the corresponding probabilities in the second divided by c, their multiplicities are multiplied by c, and M_second/M_first=√c. Indeed the conjugate gives H_q(first)−H_q(second)=2log₂(M_second/M_first)=log₂c, so their finite exponential sums satisfy Z_first(q)=c^(1−q)Z_second(q). For example 16 copies each of widths 1 and 2 versus a single block each of widths 8 and 16 have identical curves with a common inner dimension, but different masses. This example uses the equality of two irregular curves, not merely a common flat rate.

### Integer symmetric masks: a canonical representative without norm calibration

Keep the inner dimension j fixed and require positive **integer** symmetric widths. Index the distinct widths in increasing order and let their multiplicities be f_i for the first mask and g_i for the second. From the uncalibrated equivalence above put r=M_second/M_first. The second width divided by the corresponding first width is r^(3/2), while f_i/g_i=r². Both ratios and r are rational, so √r is rational. Write √r=b/a in lowest terms. The width ratio is (b/a)^3 and the multiplicity ratio is (b/a)^4. Integrality and coprimality force the exact form
`
first widths a³ z_i with multiplicities b⁴ h_i;
second widths b³ z_i with multiplicities a⁴ h_i.
`
Conversely, any such pair has equal curves, directly by the replication/scaling criterion. Thus to obtain a **unique canonical block multiset** from a curve, divide every width by the largest perfect cube dividing their gcd, and multiply every multiplicity by the fourth power of that cube's root. The resulting width gcd is cube-free. Two such normalized masks cannot be different and have the same curve: in the displayed formula cube-free gcd forces a=b=1. This is a complete classification of uncalibrated curve collisions in this symmetric integer model, including all precisions, not just at one entropy order.

## Polynomial dominance orders every precision, not just Shannon

For equal-cut symmetric masks with widths a_i or b_i, the sums and square sums agree. Write Q_A(t)=∏(t+a_i), and likewise for B. For 1<β<2, subtract the integral identities obtained from
`
∫₀^∞ t^(β−1)[log(1+x/t)−x/t]dt
   = −π x^β / [β sin(π(β−1))].
`
Integration by parts proves the formula, with natural logs here. Equal width sums cancel the linear term. Thus the difference in width power sums is −β sin(π(β−1))/π times the integral of t^(β−1) log(Q_A/Q_B). If Q_A≥Q_B on t≥0 and the two polynomials differ, A has strictly smaller power sum for every β in (1,2), hence lower H_q on [2/3,1). Equal squared widths make log(Q_A/Q_B)=O(t^−3) at infinity. Dividing by 2−β and taking β→2 shows the endpoint Shannon comparison is also strict, by the same convergent positive integral with weight t. Therefore A has lower rate at **every** precision. In particular this extends [Littlewood's polynomial comparison](https://github.com/eliottcassidy2000/math/commit/6c812dae480ebdc1a4e36e88fb9a17d3e583ba57) from its Shannon point to the full curve, including the pair (2,2,9,9,14) and (1,4,6,12,13), whose polynomial difference is 4(t−9/2)²+711. It agrees with the [three-block noncrossing theorem](https://github.com/eliottcassidy2000/math/commit/48f40c4117ce82fcc3dc4c5be3d77b7944861232) and applies to arbitrary block counts under the stated dominance.

The earlier [Pollock pressure calculation](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/pollock_renyi_twist_pressure_20261210.md) also converts a tilt into an error law. It uses orders q>1 for captured mass in a small support. The matrix problem instead uses q≤1 and the specific conjugacy above; the same formal tilting maneuver does not give an arithmetic Pollock upper bound.

## Small exact checks (Node.js)

```js
const prod=xs=>xs.reduce((p,x)=>{
  const y=Array(p.length+1).fill(0);
  p.forEach((c,i)=>{y[i]+=x*c;y[i+1]+=c;});
  return y;
},[1]);
const A=prod([2,2,9,9,14]), B=prod([1,4,6,12,13]);
if(String(A.map((x,i)=>x-B[i]))!=="792,-36,4,0,0,0")throw Error("polynomial gap");
// The conjugate samples for masses a^30: multiply by M^q.
// Exponents q=25/30,...,30/30 retain the three bases 1,2,3.
const C=Array.from({length:6},(_,j)=>1n+2n*2n**BigInt(25+j)+3n**BigInt(25+j));
for(let j=0;j<3;j++)
 if(C[j+3]-6n*C[j+2]+11n*C[j+1]-6n*C[j])throw Error("Prony recurrence");
```
