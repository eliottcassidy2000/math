# One stride-aligned width rules out every prime-lane linear lock

The [two dyadic widths](https://github.com/eliottcassidy2000/math/blob/36118e6b306c061b2bc1b813c5925b95364edf23/research/lagrange-prime-lane-two-scale-full-span.md) retain pure Pascal scaling. If one can use ordinary aligned lane sums instead, a **single** shorter width suffices.

Let p be prime, B a power of p, m a stride coprime to p, and b_i the F_p color of the ith consecutive prime, defined by reduced residue class modulo a fixed modulus and taking at least two distinct values on those classes. For any width N divisible by B define X_r(i;N)=Σ_(0≤j<N/B) b_(i+r+jB), 0≤r<B. Fix any start phase mod m.

- If N is a multiple of mpB, the vectors X(i;N) recurring arbitrarily late on that phase affinely span F_p^B.
- If N is a multiple of mB, the same conclusion holds in the quotient by the common constant vector.

For example, at binary stride seven and B=8, the single 56-site bank gives the full seven-dimensional contrast span on every phase; the smallest two-scale dyadic choice in the earlier result used 8 and 64. The 56-site bank uses ordinary equally spaced lane sums, not the original 64-site Pascal readout. The assertion is full affine span, not return of every word or a positive frequency bound.

## Why one width works

Let S be the forward shift, D=S−1. The lane sum at N is the polynomial (S^N−1)/(S^B−1), whether or not N is a power of p; the quotient exists because B divides N. Since B is a power of p, S^B−1=D^B in F_p[S]. Factor a nonzero functional polynomial M(S) of degree <B as D^v Q(S), Q(1)≠0, and let e=B−v. Choose a sequence Y with D^eY=Q(S)b, possible by forward recurrence. Applying the lane functional gives exactly (S^N−1)Y.

If it vanished eventually on the named phase, Y(i+N)=Y(i) there. The critical change is that m divides N, so the equality iterates *on the same phase*: no second width is needed. Let P be the smallest p-power ≥e+1. On a sufficiently long monochromatic color block, Q(S)b has the constant value Q(1)b_* after trimming a fixed fringe; consequently D^(e+1)Y=0 there and Y is P-periodic in its interior. In the full case P≤pB, while in the quotient case v≥1 and P≤B. Thus P divides N in either case. Since m is coprime to P, each residue modulo P is seen on the marked phase. Choose for each such residue a representative modulo N on that phase. Eventual N-periodicity fixes its Y value independent of where in a long block it is read. The whole P-periodic pattern, hence the value of D^eY, is therefore identical across all sufficiently late long monochromatic blocks. But [Shiu's theorem on strings of congruent primes](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/strings-of-congruent-primes/72849BC6261272AEC21BBEA94E2CAFBE) supplies arbitrarily late arbitrarily long blocks of each of the two distinct colors. Their D^eY values differ, a contradiction.

Discarding finitely many nonrecurrent vectors would make any putative missing functional eventually vanish, so the recurrent vectors span. Monochromatic blocks give zero in the full case because p divides N/B, and zero in the quotient because every lane value agrees. Thus they also affinely span.

This is unconditional information about mod-class colors of actual consecutive primes. It supplies neither integer Gilbreath descent nor the marked signed-prefix recurrence.
