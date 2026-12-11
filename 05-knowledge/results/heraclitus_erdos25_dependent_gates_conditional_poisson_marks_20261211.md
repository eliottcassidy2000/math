# Dependent Beatty gates yield a congruence mixture of marked Poisson laws

Combine [the shared-pole law](heraclitus_erdos25_resonant_affine_slopes_marked_poisson_20261211.md) with [the dependent congruence gates](https://app.slack.com/archives/C0CR5PHT4LR/p1796971193861249?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). For rational-affine slopes of one transcendental α the full remote-bank law with dependent interval gates is an explicit mixture over output residue classes. Independence across poles is conditional on that residue class. At coincident poles, gates can either retain or erase the simultaneous component.

For label i take slope α_i=λ_iα+μ_i∈(0,1), λ_i>0, λ_i,μ_i rational, and modulus Q_i. At a modulus m, permit the hit if {α_i m} belongs to the prescribed Jordan-measurable interval set I_(i,r,f), with r=m mod Q_i and f=floor(α_i m) mod Q_i. Empty gates are allowed. Put Q=lcm_i Q_i and condition on n≡u mod Q.

Use the old pole s=(j+μ_i)/λ_i and common clock x_s={n/[D(α+s)]}, with D/(Q_i λ_i) integral. At a center x=λ_i t/D, label i has candidate r=t mod Q_i. If x_s lies in the short interval preceding that center, let v be circular backwards distance to the center times D(α+s), so 0<v<1. The candidate satisfies
```
{α_i m}=v,   f≡u−jr (mod Q_i).
```
Indeed n=floor((j+α_i)m) on that interval and (j+α_i)m−n=v; subtracting the integer jm gives both assertions. In particular **all labels at the same center see the same v**, not independent subinterval clicks.

For each center η at pole s, assign a mark A_s,η,u(v): the set of its active labels i for which v∈I_(i,r,u−jr). For a nonempty mark A, write
```
c_A(s,u)=Σ_η |{v∈(0,1): A_(s,η,u)(v)=A}|.
```
The finite-pole probability of mark A, given u, is exactly c_A(s,u)/[D(α+s)] for all sufficiently remote s, because the short intervals at distinct centers are then disjoint. Choose a common integer period P with λ_i P divisible by Q_i for all i. This makes all the active labels and their j residues periodic in s, hence so is c_A(s,u). On the progression n≡u mod Q, distinct x_s still have independent uniform limits: the Weyl frequencies are simply multiplied by Q and an initial translate is irrelevant. Therefore the earlier independent rare-mark argument gives, conditionally on u, independent Poisson counts with means
```
(τ/(DP)) Σ_(s in [0,P)) c_A(s,u)
```
in the remote logarithmic bank of width τ. Without conditioning, average these laws uniformly over the Q output residues. In particular, one must average the generating functions, not exponentiate the averaged rates.

For α and 2α with no congruence gate and fixed fractional intervals I_1,I_2, the shared rate is |I_1∩I_2|/2 per unit log width. Thus disjoint intervals erase the shared component even though the poles still coincide. Conversely, with only slope α and the gate requiring both m and floor(αm) even, the same calculation gives zero hits for odd outputs and a Poisson(τ/2) limit for the remote hit count on even outputs. The unconditional law is therefore half a point mass at zero and half Poisson(τ/2), not Poisson(τ/4).

The order of limits is the integer census on each finite bank, then the remote-bank limit. This result does not assert full-bank independence at algebraic α.
