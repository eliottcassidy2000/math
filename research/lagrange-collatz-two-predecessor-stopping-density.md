# Two reverse steps add only one previous parity bit to the Collatz sieve

Extend the [finite-horizon one-predecessor sieve](https://github.com/eliottcassidy2000/math/commit/df4cd4fe93df566176709dfd02d9eae170cde12f) to test at every observed site whether its smallest positive odd depth-two predecessor is below the starting integer. The exact natural density left by this test is still computable in O(T²) arithmetic operations at horizon T. Keep the total halving valuation V_t and the parity of the most recent exponent; no full word history is required.

## Least depth-two predecessor

For an odd endpoint y not divisible by 3, let e=1 if y≡2 mod 3 and e=2 otherwise. Its least odd predecessor is p=(2^e y−1)/3. Any later such predecessor is obtained by p↦4p+1. If p is divisible by 3 it cannot have a predecessor; replace it by 4p+1, increasing e by two, and the replacement is coprime to 3. Once this first viable p is selected, its least odd predecessor minimizes the depth-two endpoint: it is at most (4p−1)/3, whereas every later viable site p'≥4p+1 has least predecessor at least (2p'−1)/3, which is strictly larger.

Write b for the least exponent at the viable p and let E=e+b. The resulting depth-two endpoint is (2^E y−2^b−3)/9. The chosen e,b, and hence E, depend only on y modulo 9.

## Forward compression and next transition

Let a_t be the halving exponent of the t-th accelerated step. For t≥2 the endpoint y satisfies
    y ≡ (1+3·2^(−a_(t−1)))·2^(−a_t) (mod 9).
Thus E depends just on the preceding parity p=a_(t−1) mod 2 and the latest exponent a_t mod 6. The table with columns a_t≡0,1,…,5 is
    p=0:  3 3 4 5 6 2
    p=1:  6 2 3 3 4 5 .
The new survivor condition is V_t−E≤floor(log₂ 3^(t−2)), by comparing the slope of the depth-two endpoint with 1. For t>2 equality of slopes is impossible. At t=2, equality of total exponents means the minimal reverse pair is the actual pair and returns n: the viable last exponent e cannot exceed the actual a_2, and any strict decrease of e is by at least two, while b≤2 and the actual a_1≥1. Therefore equality means e=a_2 and b=a_1, and there is no strict drop. As in the finite-horizon one-predecessor proof, other affine sign exceptions affect only finitely many seeds at fixed horizon.

Initially the one-predecessor test excludes n≡2 mod 3. Of the remaining starts, a depth-two predecessor is smaller exactly at n≡4 mod 9 (apart from immaterial finite coincidences). Indeed for n≡1 mod 3, the first odd predecessor uses e=2, and the second uses b=1 precisely when (4n−1)/3≡2 mod 3. This leaves five initial residue classes modulo 9, independent of the exact dyadic valuation word. The first step must have a_1=1 to avoid direct descent; at that point n itself is the first odd predecessor, and checking two steps adds nothing beyond the initial gate. If n is divisible by three, the next viable predecessor is 4n+1 and its least predecessor is larger than n.

In the word recurrence split the counters by p; when incrementing s to u at t, impose the two one-predecessor conditions and this new condition with a_t=u−s. For a fixed new u, all tests depend on the previous parity and the previous sum modulo six except for s<u. Twelve prefix sums per layer therefore suffice. Multiply the final word masses Σ C_T(s,p)2^−s by 5/9 instead of 2/3.

At horizons 4, 8, 10 and 20 the relative densities among odd starts are approximately .104166667, .043945313, .031450060, and .008867298. The last two use word numerators 1855/32768 and 34276280/2147483648 before the initial factor. Replayed exact true orbit and least predecessors over full combined residue periods through depth eight at large representative starts. These are finite-horizon least-counterexample exclusions only; no divergence-density or convergence claim.

The [Plasma sparse-clock conditional variance](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1130-L1172) keeps frozen weights before averaging subsequent digits. Here retaining one previous parity before pooling valuation totals is what makes an exact transition possible. The two calculations concern different measures and different events.
