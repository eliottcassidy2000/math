# A marked Markov seam separates integral defects from truncation defects

[Kim–Kitaev–Ranard, *Topological phases and extendible states*, Definition 3.5 and §8](https://arxiv.org/html/2611.39255v1#S8) turn local extendibility into a question about which channels can recover a patch without changing the reference system. [Kim, *Global Markov property of quantum Gibbs states*, §2 and §5](https://hexagonmath.org/pdf/2612.03328v1) bounds conditional mutual information using a free-energy relaxation with consistent overlaps, controlled by locality of Hamiltonian evolution. These suggest **two different tests** for a candidate arithmetic chart: what reference mark allows exact local recovery, and what exact price is paid when only the overlapped marginals are retained. The following finite module model implements both. It does not use a quantum Gibbs estimate as an arithmetic estimate or identify the missing absolute shtuka.

## The finite seam is the minimal extra record

Let H be a subgroup of a product of finite abelian groups A×B×C, and let μ be uniform on H, or on a translate. Use H_X for its projected subgroup. Form the physical gluing
```
F = H_AB ×_(H_B) H_BC,      Q=F/H .
```
Uniformity gives
```
Iμ(A:C|B) = log |H_AB| + log |H_BC| − log |H_B| − log |H| = log |Q|.
```
More is true than a scalar entropy identity. For any fixed overlap b, the supported (A,C) fiber is a coset of a subdirect product. Quotient each marginal fiber by the kernel of its comparison to the other fiber. The resulting common quotient is canonically isomorphic on both sides and has order |Q|. Concretely, after centering the fiber, if K≤U⊕V projects onto U and V then it consists exactly of pairs with matching labels in U/(K∩U)≅V/(K∩V). This isomorphism sends the class of u to the class of any paired v; different choices differ in K∩V.

Retaining this common label gives exact recovery by a channel acting only on b and the retained label: sample the matching right coset uniformly. No smaller register can recover μ: the |Q| different conditional right laws have disjoint supports, and a stochastic transcript followed by a recovery channel cannot use the same transcript outcome for two disjoint laws. The retained label can be defined using reference representatives on each b-fiber; the number of labels does not depend on that choice.

Without an extra record, **every** channel sampling C from B alone is at total-variation distance at least **1−1/|Q|** from μ when applied to μ_AB. For each b and each output c, the set of a allowed with that c has relative size at most 1/|Q| in the uniform left fiber. The recovered distribution therefore puts at most 1/|Q| of its mass on the actual support. The lower bound is attained by the conditional independent product with the correct BC marginal, namely the uniform law on F. That law also uniquely maximizes entropy at the two prescribed patch marginals, by conditional subadditivity. For any local energy E=E_AB+E_BC, its free-energy advantage over μ, in dimensionless units, is exactly log |Q|: the energies agree and only entropy changes. In this flat finite p-group model nonzero CMI is quantized in units of log p, so a nonzero seam is not an arbitrarily small error.

For tournament coordinates, put arrow differences on a triangle equal to x_j−x_i over Z/p^k (ordinary reversal bits when p=2,k=1). The three pair projections of these edge coordinates are uniform products; nevertheless the cycle closes. Given the third edge, the first and second share one full Z/p^k label, and the exact loss of reading only the two overlapping marginals is k log p. This is named triangular closure, not a count of arcs.

## Truncation and genuine integral failure are different

Now let Λ≤V=A⊕B⊕C be a single marked Z_p-submodule of a finite free ambient module. In this section subscripts X on Λ denote integral images; subscript k means image in the named ambient coordinates modulo p^k (not the abstract product quotient by p^kΛ). Write
```
F∞ = Λ_AB ×_(Λ_B) Λ_BC,
F_k = Λ_AB,k ×_(Λ_B,k) Λ_BC,k,
Q_k = F_k/Λ_k,
S_k = image(F∞ in F_k) / Λ_k.
```
For the two patches let J_AB(k) be the image in B of Λ_AB ∩ p^k(A⊕B), and define J_BC(k) similarly. There is a natural short exact sequence
```
0 → S_k → Q_k →
   (Λ_B∩p^k B)/(J_AB(k)+J_BC(k)) → 0.
```
To prove it, lift a finite matched pair independently to the two integral patches. The difference of their B coordinates lies in Λ_B∩p^k B and is well-defined modulo the two J's. Any such difference occurs by taking one integral patch lift and the zero patch on the other side. Its class vanishes exactly when the two lifts can be adjusted, without changing the finite reports, to share one integral B. This is exactly the image of F∞. The original global image Λ_k maps to zero.

Let e be the largest Smith exponent for the inclusion Λ_B⊆B (put e=0 for the zero overlap). Then Λ_B∩p^(k+e)B ⊆ p^k Λ_B ⊆ J_AB(k)+J_BC(k). Consequently
```
image(Q_(k+e) → Q_k) = S_k.
```
The identity's reverse inclusion holds because any element of S_k already has an exactly matched integral representative. Thus after e extra digits the image is *exactly* the persistent part. In particular, if the overlap is saturated there is no purely truncation-level obstruction; if the model is integrally Markov (Λ=F∞), the change-of-precision maps kill the defect after a uniform lag. This does not bound the lag for an unspecified arithmetic construction.

## Identical entropy at every precision, opposite lift behavior

Fix e>0. The two examples below have **the same conditional mutual information at every k**, namely min(k,e) log p, and both have zero rational conditional defect.

- **Genuine integral condition:** take A,C ∈ Z_p and B=0, with Λ given by A≡C mod p^e. At level k, Q_k is Z/p^min(k,e) and its stabilized reduction maps are identities once k≥e. The integral quotient is Z/p^e.
- **Overlap read loses precision:** take Λ={(x,p^e x,x): x∈Z_p}. Equal integral B already forces the two x's equal, so F∞=Λ. Mod p^k, equality of B allows a difference in p^max(k−e,0)Z_p modulo p^k, so Q_k again has order p^min(k,e). But for k≥e the reduction map is multiplication by p in the normalized cyclic coordinates and every e-step transition vanishes.

In the second example, reading B to precision k+e while reading the outer coordinates at k gives exact recovery. The first example cannot be repaired by extra B precision. Thus even **the entire entropy curve** is insufficient for deobfuscation: one needs the marked quotient and its transition maps. This is an explicit test of one integral reference lift rather than independent local optima.

## Archive transfers and arithmetic scope

The [fixed-port Bockstein delay](https://github.com/eliottcassidy2000/math/blob/main/research/marked-invariant-lift-hidden-prime-bockstein-delay.md) already shows that a defect may remain invisible until a late digit; the exact sequence distinguishes the converse phenomenon, where each level reports a defect that dies under transition. The [one-frame companion height](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/same_frame_integral_lift_height_dichotomy_20261209.md) motivates keeping the common integral coordinates before measuring cost. The [split Tate finite-precision test](https://github.com/eliottcassidy2000/math/blob/main/research/tate_ternary_wild_rational_height_threshold_20261215.md) shows why a reported good/bad prime or rational realization cannot stand in for integral thickness. The theorem here is a module-and-entropy analogue, not an identification of a Tate realization with a Gibbs state or a proof of a height bound.

In a global integral toy model with lattices Λ⊂F of equal rational rank and finite index, the stabilized p-primary quotients just computed recover
\[
\sum_p \log |(F/\Lambda)_{(p)}|=\log[F:\Lambda]
 = \log\operatorname{covol}(\Lambda)-\log\operatorname{covol}(F)
\]
in **one** Euclidean metric on the common real span. This follows from Smith form and change of lattice basis. The truncation quotients contribute nothing to this fixed-frame height identity; independently optimizing or reorienting the real frames would destroy the comparison. This equality provides no upper bound on the index for an unspecified arithmetic object.

One concrete requirement for an absolute-shtuka candidate follows: specify the marked overlap maps in a common integral object so these finite defects can be computed with transitions, then separately compare the persistent index and overlap exponent with the height in that same frame. Local marginal equality and a scalar area law alone do not supply that comparison.
