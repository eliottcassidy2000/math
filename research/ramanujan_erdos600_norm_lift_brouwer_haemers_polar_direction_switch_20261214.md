# A polar direction switch connects two very different #600 repair ledgers

The 81-vertex [quadratic-norm progression lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md) is exactly the [Brouwer–Haemers affine polar graph](https://github.com/eliottcassidy2000/math/blob/f8c09505914f4c7a3e55dd514d3fcb5abea21086/research/erdos600_brouwer_haemers_tensor_deletion_barrier_20261214.md) with one parallel class of triangles removed. This gives a three-stage switch: removing zero, one, or two directions changes the number of legal one-edge insertions from zero to zero to **648**. Removing one direction nevertheless admits the simultaneous gain of 81 restored edges.

## The shared coordinate form

Use differences (x,y,t,z) in F₃⁴, where t is the part coordinate of the norm lift. Let Q*=x²+y²−tz. For t=1 the progression edge equation is z=x²+y², and for t=−1 it is z=−(x²+y²); both are Q*=0. For t=0 the norm x²+y² vanishes only at x=y=0, and the distinct solutions are exactly vertical edges, absent in the lift. Adding the vertical triples therefore gives every nonzero isotropic difference. The substitution t=u+v,z=u−v gives x²+y²+v²−u², the displayed Brouwer–Haemers form. This is a labeled linear identification, with no need for uniqueness of strongly regular parameters.

The ten isotropic projective directions are nine represented by (h,1,Q(h)) and the vertical direction, where h=(x,y). Each partitions the whole vertex set into 27 triangles. These edge classes are disjoint and every old edge has just its line triangle. Any direction can play the missing role: swapping t,z exchanges the vertical axis with the t axis; the norm shear (h,t,z) ↦ (h+a t,t,z+B_Q(a,h)+tQ(a)) fixes Q* and carries the t axis to each (a,1,Q(a)) direction. In fact any two distinct isotropic directions can be moved to the two axes. They pair nontrivially since the form is elliptic (or first move one to the vertical axis, then the other has t≠0, and use a shear fixing vertical).

## What changes after removing a second direction

Delete the t- and z-axis triangle classes. The remaining graph is cap one by the line-page property. Removed isotropic edges have zero remaining pages: they had only their own line triangle. For any genuinely nonisotropic difference d=(h,t,z), the full graph had six old common neighbors. Denote the surviving codegree by c(d). Exactly
```
c(d)=6−2[t≠0]−2[z≠0]+2[h=0 and tz≠0].
```
A removed t-axis edge incident to either endpoint destroys one wedge precisely when z≠0: on that axis the isotropy test for the other leg is affine linear with nonzero slope z, and the solution is nonzero since d is not isotropic. The z-axis has the analogous slope t. A wedge is double counted only when its two legs come from the two distinct removed axes. This happens exactly for h=0 and tz≠0, and then the two opposite rectangle corners are the two double counts.

Hence c(d)=2 exactly when h≠0, t,z are both nonzero, and tz≠x²+y². There are eight choices of h and two choices of (t,z) per h, giving 16 legal partners per vertex or 648 legal nonedges. The 80 nonzero differences check directly: four have codegree 0, sixteen codegree 1 (surviving edges), sixteen codegree 2, thirty-six codegree 4, eight codegree 6. These counts classify **individual** insertions, not simultaneous use of all 648. The line class recovered by restoring an entire missing direction is a different, coordinated move.

The older [marked quadratic-level construction](https://github.com/eliottcassidy2000/math/blob/8649e1ee0f3875f8fed4117d94d349a36a182b4d/05-knowledge/results/divisor_norm_ball_20261021/DIVISOR_NORM_BALL.md) keeps the norm level when changing geometric data. Here the ambient norm level is literally fixed, and only the permitted directions change. This series of test hosts distinguishes insertion-only barriers but says nothing about their prevalence on actual large cap-one extremizers.
