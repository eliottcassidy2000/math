# Cycle 077 — complete carousel Hamiltonian isothermal staircase

Manifest 000077 title only; independent tournament analysis. Roots: [isothermal pentagon pressure margins](https://github.com/eliottcassidy2000/math/commit/5e4f707b819e82cb270ed143d8f1a1f33c2e1), [micro/macro apex balance](https://github.com/eliottcassidy2000/math/commit/4a4d5cbfade83ce77acdaf2612c7800161fd2f7d), [factorial staircase hierarchy](https://github.com/eliottcassidy2000/math/commit/fe6af725553867e04feaa5405223b201c01683fd). Extends the exact two-head window of 076 to ALL positive quadratic scales.

In the same giant transitive carousel, write j=m+1-r for the number of missing giant blocks relative to maximum. For each FIXED j>=0,
      lim_(m->infty) (1/m) log[c_(m,m+1-j)/m!] = log(j+1).
Upper bound is 076's extraction inequality c/m! <= (j+1)^m(Cm)^(4j). For matching lower bound choose omitted A labels1..j and omitted B labels m-j+1..m in the triangular Ferrers board. Match the remaining m-j rows to allowable columns. In row i=j+1,...,m-j exactly j+1 lower columns remain available; final j rows have j,j-1,...,1 choices. Thus for m>=2j the partial matching count equals (j+1)^(m-2j) j!. Order these m-j pairs, all internal gaps. Put the omitted B sites (in ascending order) as prefix before the first G, and omitted A sites (ascending) after last G as suffix. Both paths valid since every B beats G and G beats every A. Every ordered partial matching gives distinct macro word and maximal permitted r=m+1-j for that remainder. Therefore
      c_(m,m+1-j) >= (m-j)!(j+1)^(m-2j) j!,
which matches exponential rate, including j=0.

THEOREM. Fix c>0 and N/m²→c. Define normalized pressure 
      P_m(c)= (1/m) log[H_m(N)/(m!(m+1)^N)].
Then P_m(c)→ max_{j>=0} [log(j+1)-cj].
For a fixed j this is the exact rate of its positive path-cover contribution, because F_r/r^N→1 by coupon union bound and (N/m)log(1-j/(m+1))→-cj. To justify the maximum over the entire bank rather than fixed coordinates only: for j large, log(j+1)<=c*j/4, and the upper bound above with r^N has exponent <= -c m j/4 for sufficiently large m, since N/(m+1)>c m/2 and O(j log m)=o(mj). The total far tail is exponentially negligible; finitely many j remain. This also proves concentration: at any c away from a transition, the fraction of H supplied by its unique maximizer tends to1 exponentially in m. At a transition, only two adjacent maximizers can remain on exponential scale; subleading factors govern their relative weights.

The maximizing defect j is exactly the staircase:
 j=0 for c>log2;
 j>=1 for log((j+2)/(j+1)) < c < log((j+1)/j);
 at boundaries the adjacent two tie.
Thus transition rungs log2, log(3/2), log(4/3), log(5/4), ... . The normalized pressure is convex piecewise linear, with slopes -j and derivative jumps1. The full two-coordinate smoothing at first boundary is the sqrt2*e^-c profile from 076 after m log m recentering. Later transition subleading prices remain to derive; this theorem does not assert they all have sqrt2 constants.

This is a literal discrete isothermal curve for the Hamiltonian enumeration family: number of absent giant blocks is the conjugate variable to inverse giant-size scale. It differs from a formal statistical analogy because both upper and lower macro counts give the same exponent and the far tail is controlled. This does not settle Chan-Pak's eventual exact spectrum or Nemenyi's unrelated continuous theorem.
