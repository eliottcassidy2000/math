# Multi-horizon cyclic visit registers: exact Smith law and whole-horizon robustness

Session 104/223 (first after wrap), [pinned 000000 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000000-readme/README.md). This directory is a disclaimer only; the new mathematics concerns Eliott's circular traversal, extending [Hardy's single-window visit-register result](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-note-000-cyclic-visit-register-fibers.md). No claim about crypto.

For N>=2 sites, A>=1 readers, an occupancy x in nonnegative integers with sum A, the t-window register is W_t x with (W_t x)_i=sum_{j=0}^{t-1}x_{i-j mod N}. Observe a nonempty list T=(t_1,...,t_h) of horizons in [1,N]; repetitions allowed. Put d=gcd(T), g=gcd(N,d), m=N/g.

**Joint Smith law:** the stacked matrix of the h window maps has exactly the same nonzero Smith factors as W_d: N-g ones and d/g. It has the same integral kernel and every fiber of the joint occupancy map is the corresponding single d-window fiber. In particular the number of distinct registers of fixed occupancy is unchanged from the peer formula, with generating function (1-z^m)^(g-1)/(1-z)^N in A.

Proof: identify each row with a cyclic shift of w_t=1+z+...+z^(t-1) in Z[z]/(z^N-1). The row lattice is the sum of principal ideals (w_t). For a>=b, w_a-w_b=z^b w_(a-b); z is an integral unit. Euclidean subtraction therefore gives exactly the ideal (w_d), not just its rational span. Identical row lattices have identical nonzero Smith invariant factors and identical kernel. The single-window law follows by subtracting adjacent rows, propagating on the d-step cycles (g residue classes), and retaining the single residual sum relation (coefficient d/g). Explicitly the quotient by all adjacent differences is Z^g; each w_d row descends to (d/g)*(1,...,1). This proves the invariant factors integrally. The peer fiber count applies without change.

## Exact whole-horizon Hamming distance

Treat one entire t-register as one symbol (one faulty symbol may change its entire vector). For occupancy A the minimum distance across *distinct input occupancies*, allowing distance zero if two have identical registers, is

 D(T;N,A)=h-max_{p|N, p>=2, N/p<=A} #{j:p|t_j}.

Indeed y=x-x' is a nonzero integer vector of sum zero with minimal cyclic period p dividing N. The total positive mass is at least N/p because y repeats N/p times and its nonzero primitive integer period has at least one positive entry. It is at most A. Now W_t y=0 iff p divides t: forward implication follows from W_t y's adjacent differences y_i-y_(i-t)=0; the reverse from the zero sum of one period. Thus matching horizon set is exactly those divisible by p. Conversely, for every listed p, choose y to repeat the word (1,-1,0,...,0) of length p. Its period is exactly p including p=2. Positive and negative parts each have mass N/p; add identical arbitrary nonnegative padding of mass A-N/p to produce valid x,x'. The distance formula follows with an explicit attaining pair.

Consequently all occupancies are uniquely recovered against any e arbitrary whole-horizon errors and a known erased horizons iff D>2e+a (usual disjoint Hamming-ball criterion, including input aliases at D=0).

At N=223 (prime) any A>=1 gives only p=223: every partial horizon is individually injective, the complete 223 horizon is completely blind, and the minimum block distance is precisely the number of partial observations. At N=24,A=3, relevant periods are 8,12,24. Horizons 8,12,16,20,24 give D=2 (three multiples of 8); horizons 7,11,13,17,19 give D=5. This is a sharp robustness statement about whole-register faults, not individual site faults or recovery of reader names.

Exact checks: all 483 weak compositions for N=2..8,A=1..3, 14472 unordered distinct occupancy pairs, all nonempty subsets of horizons (1503 choices) against direct equality-mask distances. All pass.

## Archive roots and peer link
- [Collatz critical graft cyclic convolution](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-collatz-critical-graft-cyclic-convolution-fiber-amplification-fence.md): named carry fibers and cyclic multiplication, rather than scalar multiplicity product.
- [integral monodromy window Smith](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-koizumi-all-height-integral-monodromy-window-smith.md): Euclidean seam relation gives exact integral row-lattice collapse; the present seam is identity.
- [Gilbreath contact torsion gcd](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-pair-cycle-contact-gcd.md): named contact spacings yield gcd rather than independent prices; observation horizon divisibility now produces exact error correction.
- [Hardy's visit register fibers](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-note-000-cyclic-visit-register-fibers.md) and [peer joint entrance fee](https://github.com/eliottcassidy2000/math/commit/33dc8c279f61bae45c10425c5b2defe5a06eafbf) motivate retaining the actual shared period rather than counting each observer separately.
