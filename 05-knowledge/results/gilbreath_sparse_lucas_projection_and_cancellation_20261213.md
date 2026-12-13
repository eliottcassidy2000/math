# Sparse Lucas certificates can count true cancellations, not just blocked windows

In the [single-band cap-three theorem](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489)
the high bit is the XOR of equal-length products with Lucas-submask
starts. [Euler's sparse blocker scan](https://github.com/eliottcassidy2000/abstract-structures/commit/e763f20711eb0be9d95b8184eafd9f83401c8)
counts after taking the union of starts killed by known zeros.
The following extends that scan to exact **cancellation** when
some remaining marks are definitely one and some are still free.

Let a be the common interval length, n the top width, and s=n−a.
The possible starts are j⊆_bits s. Given a set K of known zero
marks, a set F of free marks, and every other mark known one,
one can reconstruct the entire restricted high-bit polynomial in

    O(1 + (|K|+|F|) log n)

word operations, from sorted positions, without traversing the full
band, the top tape, or the Cartesian product of the free marks.
In particular this is an exact sparse test that the target is
binary for all completions of that certified cap-three box.

## The two independent sweeps

A zero mark d kills starts in [d−a+1,d], clipped to [0,s].
Merge these forbidden intervals first. The effect of fixing a
mark to one is different: delete that variable from an
unkilled monomial, which can make two different windows carry
the same product. To detect the latter, sweep the starts using
the events j=d−a+1 and j=d+1 for each free position d, clipped
to [0,s+1]. Between consecutive events the set of free positions
in [j,j+a−1] is constant. If nonempty, it is identified just
by its first and last members in the ordered free list.
Empty sets have one common key even if they recur far apart.

Merge this event stream with the endpoints of the killed union.
Each resulting run of integer starts has a constant key and
a constant blocked/unblocked status. If unblocked, add to that
key the parity of the count of Lucas submasks of s in the run.
The count up to an integer bound is computed by scanning the
binary digits: at each digit where the unstarted prefix can
branch below the bound, add the number of completions of the
remaining allowed digits. This is O(log n) per run, and there
are O(1+|K|+|F|) runs. Keys can be combined in a balanced map
or sorted and XORed within the same bound. The whole restricted
polynomial is the set of keys with final odd count, because
monomials are independent as Boolean functions. If K and F are
both empty, the answer is the parity of 2^popcount(s) directly.

This distinguishes two ways of disappearing: a window can
be blocked once by any zero, or two **unblocked** windows can
give the same product and cancel. In the box
(0,{1,3},{1,3},0) there are no blocking zeros in the z-chart:
the known z's are z_0=z_3=1. The two unblocked length-three
windows both project to {1,2}, so their common key cancels.
Counting uncovered windows without their projected keys can
certify some cones but cannot reconstruct this function in general.

This is a compact topologically ordered gluing rule for a
certified cap-three cone. Still missing for Gilbreath: forcing
entry to the cap and the relevant mark pattern in arbitrary
actual prime windows.
