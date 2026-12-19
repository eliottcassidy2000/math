# The discrete inactive marks have a limit independent of the cover-face position

The [general leading constant and cover-face limit](https://github.com/eliottcassidy2000/math/blob/307d8190d50653ac2e0690e879d6f61e105a9369/research/erdos367-935-general-cover-face-limit-and-leading-constant.md) gives uniform normalized log coordinates on the optimal face F. Its normal integral also identifies the **unscaled inactive powerful parts**, including their joint law with the transverse active fluctuation. This separates a coordinate whose log is o(log T) from one whose actual integer mark has a tight limiting distribution.

Keep the notation I for coordinates identically zero on F, J for its other coordinates, V for the tangent space in J, E for rows tight on all of F, and L=log T. Choose u⁰ in relint F. Under the simultaneous event, observe
```
m_I = actual integer marks at I,
W = pr_(V^⊥)(log(actual marks at J)−L u⁰_J),
V_T = u⁰_J + pr_V(log(actual marks at J)−L u⁰_J)/L.
```
Then the joint limiting law is uniform volume on F for V_T, **independent of the pair (m_I,W)**. For m_I fixed, its W law has density proportional to
```
1{ A_(E,J) w ≥ −A_(E,I) log m_I } exp(−c_J·w),
```
where proportionality means normalizing separately for that mark when its limiting probability is positive.

More explicitly, before normalizing across marks, weight each inactive mark m by
```
K(m) · ∫_(A_(E,J)w ≥ −A_(E,I)log m) exp(−c_J·w) dw,
K(m)= Σ_{s,a_I: s_i a_i^(m_i)=m[i], i∈I}
      H(s) (∏_{i∈I} a_i^(−m_i)) (∏_{i∈J}s_i^c_i).
```
Here in K(m), the exponent m_i in a_i^(m_i) and a_i^(−m_i) is the fixed carrier exponent, not an entry of the mark vector. The series is absolutely summable once multiplied by the normal integral. Although H is a signed correction, the resulting mark weights are nonnegative because they are limits of true event probabilities.

## Proof

In the linked normal-integral argument keep the actual marks on I rather than summing them immediately. For fixed Euler atom s and inactive carrier values, translate its normal integration variable by pr_(V^⊥)(log s_J). This removes the active correction from every tight row because those normals lie in V^⊥. It also multiplies the exponential density by ∏_(i∈J)s_i^c_i, since c_J is orthogonal to V. The remaining constraints depend only on m_I. Tangential bits of log s_J divided by L vanish for each fixed atom. Thus any bounded continuous test of the displayed transverse variables and any bounded test of the discrete mark multiply the uniform tangential integral by a factor independent of the point on F. The original lowered-cost domination is unchanged by these bounded tests. It permits signed summation, proves tightness via the same exponential normal tails and summable discrete bound, and gives the formula after dividing by the positive leading constant.

This gives a precise sense in which forced zeros are not empty sites: they retain a nontrivial discrete law. It is a limiting density law; no pointwise Erdős bound follows.