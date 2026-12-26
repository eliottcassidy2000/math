# Exact finite simplex energy for a bounded-displacement arithmetic calibration

This sharpens the finite rank-one and geometric calibration discussion following [minimal supplemental quotient palette](https://github.com/eliottcassidy2000/math/commit/f02e44051fe29da2be71b42a0c359c525ec72e19) and [finite scalar precision law](https://github.com/eliottcassidy2000/each-problem/commit/5ead0e1158fd3d352d15556dbad68071d1087cbd). Keep the actual displacement bound rather than allowing arbitrary permutations of a raw residue ray.

On one ray of target integers, index the m marked targets consecutively, with all later weights zero. Suppose the possible permutation π has displacement at most h indices (h≥1). For a vector calibration v_i∈R^r, v_i=0 past m, use loss
    L(π)=Σ||v_i||²−Σ⟨v_i,v_π(i)⟩=(1/2)Σ||v_i−v_π(i)||².
To guarantee loss ≥1 whenever a marked target is moved, necessary and sufficient conditions are
    ||v_i−v_j||≥1 for 1≤i<j≤m, j−i≤h,
    ||v_i||≥1 for max(1,m−h+1)≤i≤m.
Necessity tests a single transposition within displacement h, including one crossing the cutoff. Sufficiency: every nontrivial permutation involving at least one marked target has at least two moves incident to marked targets, each of squared distance at least 1. This is an exact bounded-move graph calibration; the spectrum or convergence of a genuine Collatz orbit is not being tested.

**Theorem.** For rank r≥h the exact least energy E=Σ||v_i||² is:
- if m≤h, E=m;
- otherwise put l=m−h, b=h+1, q=floor(l/b), s=l−bq, and n_c=q+1 for 0≤c<s, n_c=q for s≤c<b. Then
    E = h + (l²−Σ_c n_c²)/(2l)
      = h + l/2 − [s(q+1)²+(b−s)q²]/(2l).
Thus the interior density h/[2(h+1)] has an exact finite-size correction and exactly h units of terminal energy. The same formula gives the sharp rank-one first-error case h=1, including the odd-length correction. No larger rank can improve it.

## Prefix lower bound by coupled clique sampling

Ignore the last h marked sites (each already costs ≥1). The l-site free prefix is the h-th power of the ordinary path, with colors c=i mod b and counts n_c. Set α_c=n_c/l, omitting empty color classes. For 0≤U<1, choose one site independently in index but *not independently in phase*: choose position
    I_c(U)=c+b floor(n_c U)
for each nonempty color. Every chosen site of a color is uniform under U, and the entire chosen set is always a clique. Indeed all n_c are q or q+1. Within either count group the quotient floor is identical; if the larger group has quotient one larger, its colors are the earlier residues c<s and the smaller group the later c≥s. Hence the index range is still at most b−1=h. The difference of the two quotient floors is never more than one. When l<b only the first l colors exist and the clique assertion is immediate.

The weighted variance identity yields, for every U,
    Σ α_c ||v_Ic||² ≥ Σ_(c<d) α_c α_d ||v_Ic−v_Id||² ≥ Σ_(c<d) α_c α_d.
Average over U. Since α_c/n_c=1/l, the left side becomes precisely E_prefix/l. Multiplying proves E_prefix≥(l²−Σ n_c²)/(2l). This accounts for every position including incomplete color periods, not just disjoint complete cliques.

## Exact attainment with one simplex and normalized cutoff rays

For m≤h take orthonormal unit vectors (rank h is sufficient), attaining m. Otherwise use b vertices s_c of a regular simplex of edge length 1 in R^h. Center at the weighted barycenter μ=Σα_c s_c and assign each free prefix site the periodic vector p_c=s_c−μ. Every required distance is 1 and prefix energy attains the above bound. Each norm a_c=||p_c||≤1 (convex combination of edge vectors). In the final h sites use the same color directions normalized to unit length, p_c/a_c. No zero ray occurs in the terminal bank: with at least two nonempty prefix colors all p_c≠0; if l=1 the sole zero color is the initial one, absent from the next h sites.

The only issue is a distance with at least one normalized endpoint. For different colors, ||p_c−p_d||=1, and 0≤a_c,a_d≤1. If a_c,a_d>0, cos θ=(a_c²+a_d²−1)/(2a_ca_d). To normalize one endpoint the needed inequality cos θ≤a_d/2 is equivalent to
    (a_c−1)(a_c+1−a_d²)≤0,
which holds. To normalize both, the needed inequality cos θ≤1/2 is a_c²+a_d²−a_ca_d≤1, true on the unit square (a convex quadratic, maximum at a corner). If one endpoint is zero, a normalized other endpoint has distance exactly one. Thus all path-power constraints hold and each tail site costs exactly one. This proves the exact lower bound is attained.

For h=1, l=m−1 and n_0,n_1 differ by at most one; E=1+l/4 for even l and 1+l/4−1/(4l) for odd l, with m=1 handled separately. For arbitrary h the normalized precision is 1/E on a single ray; energies add over independent raw residue rays. When m is large relative to h, E=h + (h/(2(h+1))) l − s(b−s)/(2b l), displaying the exact remainder correction. This is an optimal arithmetic audit under the allowed move graph; it does not force structural labels to be raw, nor prove convergence.

## Replay

Exact grid coupling and rational squared-norm checks for 1144 cases 1≤h≤16, 1≤m≤80 with m>h: 60424 coupled clique choices and 10528 norm calculations. No numeric optimization used.
```python
from math import lcm
C=K=N=0
for h in range(1,17):
 for m in range(h+1,81):
  l=m-h;b=h+1
  ns=[max(0,(l-1-c)//b+1) for c in range(b)]
  D=lcm(*(a for a in ns if a));hits=[0]*l
  for t in range(D):
   I=[c+b*(a*t//D) for c,a in enumerate(ns) if a]
   assert max(I)-min(I)<=h
   for i in I:hits[i]+=1
   K+=1
  assert all(hits[i]*ns[i%b]==D for i in range(l))
  S=sum(a*a for a in ns)
  v=[l*l-2*l*a+S for a in ns] # ||p_c||^2=v_c/(2 l^2)
  assert all(0<=a<=2*l*l for a in v)
  assert sum(a*x for a,x in zip(ns,v))==l*(l*l-S)
  assert all(v[i%b]>0 for i in range(l,m))
  C+=1;N+=b
assert (C,K,N)==(1144,60424,10528)
```

## Archive crosswalk

- [Raw-residue bounded calibration](https://github.com/eliottcassidy2000/each-problem/commit/40df06756b7634ca811147131ba013768c5c6a34) and [palette minimality](https://github.com/eliottcassidy2000/math/commit/f02e44051fe29da2be71b42a0c359c525ec72e19) supply the displacement horizon on each ray. The actual bandwidth h, rather than an unrestricted permutation, is essential.
- [Named unit-distance contacts](https://github.com/eliottcassidy2000/math/commit/8c511fdf69bfad3c2d222582dfd209d78ef18687) motivate the exact geometric energy minimization; [flip-rank orbit covering](https://github.com/eliottcassidy2000/math/commit/41e5f8f818c11b768be7b38b8f44444c1b06fef6) separates rank and carrier.
- [One-seam contact geodesics](https://github.com/eliottcassidy2000/math/commit/36bb46848466f52f854f00a9263419441424512c) likewise retain the physically allowed transitions, not the full orientation cube.
