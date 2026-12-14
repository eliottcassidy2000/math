# Two marked returns distinguish every dual Grassmann pair

The [projective point/hyperplane Artin example](https://github.com/eliottcassidy2000/math/blob/681a99fbb492ff69dede281965bc6fc2d8b5a4d0/research/fermat_fano_divisor_hensel_artin_same_frame_20261214.md) has indistinguishable single Frobenius reads but separates two commuting marked returns. The same phenomenon holds **uniformly for every complementary dimension pair**: for V=F_q^d and 1≤k<d/2, the two GL(V)-sets Gr(k,V) and Gr(d−k,V) agree on the complete cycle type of every group element, yet the same pair of commuting transvections distinguishes them. There is also an exact classification of which pairs of commuting transvections can do this.

This is a finite Artin/Frobenius observation theorem. Grassmannian annihilator duality is classical. No construction or analytic trace statement for the actual absolute shtuka is asserted.

## 1. Every cyclic read is identical

Taking the annihilator exchanges dimensions k and d−k and transforms g into its inverse transpose. Invariant subspaces for an invertible operator and its inverse are the same, and every matrix is similar to its transpose (rational canonical form). Thus all fixed counts for every g and all its powers agree. Möbius inversion in the power index gives the same individual cycle type. In particular every unmarked trace of a word in an arbitrary tuple agrees when it is read as a single group element.

## 2. One universal pair and an exact product identity

Take u=I+e₁e₂* and v=I+e₁e₃*. They commute. Write L=⟨e₁⟩ and K=ker(e₂*)∩ker(e₃*). A subspace is fixed by both iff it contains L or is contained in K. Let G(n,k) be the Gaussian binomial, zero outside 0≤k≤n. Inclusion-exclusion and the Gaussian recursion give
```
F(k) = G(d−1,k−1)+G(d−2,k)−G(d−3,k−1)
     = G(d−1,k−1)+q^k G(d−3,k).
```
For d≥4 the signed generating polynomial for the two common-frame counts is
```
Σ_k q^(k(k−1)/2) [F(k)−F(d−k)] t^k
  = q^(d−2) t (q^(d−1)t²−1) ∏_{i=2}^{d−3}(1+q^i t).
```
The product is empty at d=4. For d≥5 apply the q-binomial theorem: the unreflected generating polynomial is
```
t ∏_{i=1}^{d−1}(1+q^i t) + ∏_{i=1}^{d−3}(1+q^i t).
```
The reflected one is
```
∏_{i=0}^{d−2}(1+q^i t) + q^d t³ ∏_{i=2}^{d−2}(1+q^i t).
```
Cancel their common factors and subtract to obtain the identity; d=4 follows directly from F. For d=3 the point-plane gap is F(2)−F(1)=q.

To see that no nonmiddle k is missed, let m=d−4 and multiply t by q^(-(d−1)/2). The remaining product has weights paired with their reciprocals, so its coefficients e₀,…,e_m are symmetric and, by strict Newton inequalities, strictly increasing up to the middle (with equal central pair for odd m). The coefficient of k in the normalized signed polynomial has the sign of e_{k−3}−e_{k−1}, with out-of-range coefficients zero. For k<d/2 the index k−1 is strictly closer to the middle m/2, so the sign is strictly negative. Thus the larger-dimensional Grassmannian always has more fixed frames for this common-image pair. The least separating arity is exactly two. For example, d=5,q=2 gives 19 common 2-planes versus 35 common 3-planes, and d=6,q=2 gives 47 common 2-planes versus 79 common 4-planes.

## 3. Which commuting transvection pairs separate?

Write the two rank-one nilpotents as N=a f and M=b h.

- If the image lines and covector lines coincide, the two maps are scalar multiples. The tuple-stability test reduces to a single transvection, so there is no separation.
- If only the image lines coincide, independent covectors reduce the pair to the displayed common-image frame by choice of basis (including any nonzero coefficients in the two dual coordinate forms). The common-frame gap is exactly the one above.
- If only the covector lines coincide, transpose exchanges dimensions and changes the sign of the same gap.
- If both pairs of lines are distinct, commutation forces NM=MN=0 (any nonzero product would give the two different image lines as the same line). Choose preimages x,y with (f(x),h(x))=(1,0) and (f(y),h(y))=(0,1), then extend a,b inside their common kernel. On ⟨a,x⟩ and ⟨b,y⟩, the two operators act as separate rank-one Jordan blocks. They are simultaneously similar to their transposes by exchanging the two basis vectors in each block. Thus annihilator duality gives identical common fixed counts in every complementary dimension.

This identifies the missing mark exactly: an **ordered pair of simultaneous returns sharing one image or one covector, but not both**. Merely checking commuting order, cyclic orbit types, or counts of word traces leaves the Grassmann dual invisible. In the pair-of-pants finite diagram, a diagonal frame carries real information that cannot be recovered by composing or multiplying the scalar traces.
