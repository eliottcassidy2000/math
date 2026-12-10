# An exact density for inverse collisions on one-layer prime wrap boards

**Proved.** Let \(q\) run through odd primes, take one layer of adjacent matchings, and choose \(r\) uniformly among the shorter nonzero wraps. Read the maximum reachable cycle count \(C\) and minimum work \(W\) among schedules realizing it. The proportion of wraps whose \((C,W)\) reading is shared by a different shorter wrap tends to
\[
 \boxed{\frac{2}{\zeta(2)}
     \left(\operatorname{Li}_2(2/3)-\operatorname{Li}_2(1/3)\right)}
          =0.5678752308\ldots .
\]
Every fiber has size at most two. This counts ambiguous wraps, not just distinct ambiguous readings; the latter contribute one per two wraps. It specializes the inverse-sail idea to the first depth where collisions can occur.

## 1. The positive-difference sheet of a two-element fiber

The [stopped Farey construction](hamilton_macroscopic_depth_one_twelfth_20261210/README.md) and [minimum-work theorem](hamilton_shallow_wrap_minimum_swap_work_20261210.md) express a shallow wrap via two adjacent bracketing Farey types, with multiplicities \(S,T\), \(C=S+T,\ W=ST\). The two multiplicities are primitive as a pair, because the Farey types are a unimodular basis and the target pair \((r,q)\) is primitive. The deep wrap \(r=1\) has \(C>q/2\) (whereas every shallow cycle has positive winding and thus \(C\le r<q/2\)), and has no collision.

Reflect the wrap if necessary to place \(S\le T\) on the first, lower Farey endpoint. If \(S=T\), primitivity gives \(S=T=1\); the only possible ambiguity is a swap of denominators, which is reflection and counts as the same shorter wrap. Otherwise this placement fixes its orientation without ambiguity. If the denominators are \(b,d\), then
\[
                     q=bS+dT,\qquad T\le b,\quad S\le d.
\]
The inequalities express the one-layer cone: the absolute displacements of the two types are \(T,S\), respectively. The exposing condition is \(|b-d|<C\). Indeed their difference is outside both copies of the cone exactly under this inequality, which is the neighboring-basis condition for the [joint Haar sail chart](hamilton_shallow_wrap_joint_work_cycle_tail_20261210/README.md#full-joint-haar-density-optional-uses-hecke-equidistribution). For a given ordered \((S,T)\), the difference \(b-d\) varies by steps of \(C\) under the integer length equation. Thus there are at most two candidates and, if there are two, one has positive difference and one negative: the nonzero residue class modulo \(C\) has those two representatives inside \((-C,C)\). The zero residue class cannot yield a distinct pair (and in prime size \(C<q\) it is impossible).

Starting on the positive sheet \(b>d\), the other candidate is \(b'=b-T,\ d'=d+S\). Exactly one additional cone condition is needed: \(b\ge2T\). The denominators are positive and coprime (any common divisor divides \(q\), and both are less than \(q\)). For \(T>S,\ b\ge2T\), the new pair also has both denominators at least two, except possibly the old \(d=1\) which is excluded already on a shallow wrap: with \(d=1\), the exposure inequality \(b-1<C\) and \(b\ge2T\) would imply \(2T\le S+T\), impossible. Coprime ordered denominators at least two give unique neighboring fractions in \([0,1]\) by solving the unit determinant equation. The second candidate satisfies the cone and exposure conditions, so it is the supporting pair at its weighted target slope. The two raw orientations have different denominators and cannot correspond to reflected twins: reflection swaps which endpoint has multiplicity \(S\), and \(S\ne T\). This establishes a bijection between positive-sheet candidates satisfying the extra condition and two-element shorter-wrap fibers.

## 2. Haar area of the positive collision sheet

In the normalized winding lattice, write the upper and lower vectors as \((x,y),(u,-z)\), \(y,z>0\), with \(xz+uy=1\). The physical orientation above corresponds to \(y\ge z\), \(x>u\); the new cone condition is \(x\ge2y\). Put \(c=y+z,\ \theta=y/c,\ D=(x-u)/c\). The [joint Haar normalization](hamilton_shallow_wrap_joint_work_cycle_tail_20261210/README.md#full-joint-haar-density-optional-uses-hecke-equidistribution) gives measure \(c\,dc\,d\theta\,dD/\zeta(2)\). In the positive collision sheet \(1/2\le\theta\le1,\ 0<D<1\), the conditions \(x\ge2y,\ u\ge z\) become
\[
       c^2\le\frac1{\max(\theta(2-D),(1-\theta)(1+D))}.
\]
They include \(x\ge y\). Haar boundaries of all these inequalities have measure zero, so [Eskin–Oh equidistribution](https://arxiv.org/abs/math/0409507) on the normalized prime index lattices applies to their indicator. Reflection doubles the fraction of points placed in the prescribed orientation, and each accepted positive-sheet point has exactly one negative-sheet partner. Thus the collision fraction is four times the Haar mass of the displayed sheet. This is \(2I/\zeta(2)\) with
\[
          I=\int_0^1\int_{1/2}^1
            \frac{d\theta\,dD}{\max(\theta(2-D),(1-\theta)(1+D))}.
\]
For \(D\le1/2\), the inner integral is \(\log2/(2-D)\). For \(D>1/2\) split at \(\theta=(1+D)/3\); the integral is
\[
       \frac{\log(3/[2(2-D)])}{1+D}
           +\frac{\log(3/(1+D))}{2-D}.
\]
Substituting \(x=1+D\) in the first term and \(x=2-D\) in the second leaves \(\int_1^2-\log(1-x/3)\,dx/x\): the extra \(-\log2\log(4/3)\) cancels the interval \(D\le1/2\). This gives the stated dilogarithm difference.

The [finite replay](../../04-computation/experiments/hamilton_one_layer_inverse_collision_density_20261210.js) enumerates the full shorter-wrap grid on five primes by the stopped sail, never finds a fiber above two, and gives \(14{,}199\) double fibers at \(q=100003\), i.e. ambiguous fraction \(0.56794864\). The [marked rational peak law](hamilton_shallow_wrap_marked_rational_peaks_20261210.md) suggested retaining work as a reversible mark before integrating a geometric region; here the dilution at the other depth is not used.
