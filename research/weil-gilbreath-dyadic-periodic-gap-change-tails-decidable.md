# The dyadically periodic exception has an effective boundary period

The [eventual recovery theorem for bounded changes](https://github.com/eliottcassidy2000/math/blob/991c610ee61cf0159251aa5236fb67c9ff172693/research/gilbreath-eventual-recovery-after-finitely-many-large-gap-changes.md) handles non-dyadically-periodic change parity. There is a complementary exact description when the **integer** absolute change tail itself is dyadically periodic. This includes finite shocks and periodic ramps, and makes the different behaviors decidable for any stated seed and repeated motif.

Let g_i be the positive half-gaps from 3, and let w_i=|g_(i+1)−g_i|. Suppose w_i∈{0,1,2} for i≥L and that this integer tail is periodic with period P, a power of two. The first L values of w can be arbitrarily large. Then:

1. The half-gap complete-prefix tips are eventually periodic with period dividing 2^L.
2. The physical odd leading column, including any prior failures, is eventually periodic with period dividing 2^(L+1).
3. A computation using the finite shock prefix and one motif decides whether that leading column is eventually always 1; no inference about an unspecified continuation is needed.

## From a periodic tail to finite support

Write D for adjacent absolute differences. On the periodic w-tail, D^P w has parity (1+E^P)w=0 by Lucas / the binary Frobenius rule. Values stay between 0 and 2, so the tail of D^P w lies in {0,2}. Divide by two there: subsequent differences are binary XOR. One more P-fold again acts as 1+E^P and gives zero. Consequently D^(2P) w is exactly zero from position L on. Its first L entries are computable using the original values only through index L−1+2P.

For n≥1 the half-gap apex on g_0,…,g_n is (D^(n−1)w)_0. After the above finite reduction this is the first coordinate of the triangular recurrence

    u_i(t+1)=|u_i(t)−u_(i+1)(t)|,   0≤i<L,
    u_L(t)=0.

The last nonzero slot u_(L−1) is constant. Work upward: once the next coordinate is periodic with period Q, the Poincaré map of the current coordinate is the composition of Q maps x↦|x−a|, with periodic fixed drivers a. The interval of integer values from 0 to the inherited height cap is invariant and finite. Every map in the composition is 1-Lipschitz. On a periodic orbit of any such self-map the distances are preserved: apply the same inequality around one common orbit period to get equality in each step. A finite isometry of a subset of the real line has order at most two, since it must fix or swap the endpoints and then every point is determined by distance to an endpoint. Thus the current coordinate eventually has period dividing 2Q. This proves the stated 2^L bound (in fact 2^(L−1) suffices when L≥1). The same argument includes L=0, where the tips are eventually all zero.

## A sharper bound: the fourth slot cannot double period four

For L≥4, improve the tip bound to 2^(L−2) and the odd-boundary bound to 2^(L−1). It suffices to exclude period eight at the fourth slot from the right. If the third slot has settled to period at most two, our general doubling lemma already gives this. Otherwise its forcing is the period-two pair b,c with b≤c, since the second slot alternates by the constant rightmost driver; choose the time origin with b first.

Put A=b+c. The period-two return map for the third slot is x↦||x−b|−c|, whose only decreasing interval is [b,A]. A nontrivial two-cycle must lie in that interval: equality in the Lipschitz bound between the two cycle points requires slope −1 all the way between them. The two values therefore sum to A and each is in [b,c]. The third slot's four outputs take the form

    a, a−b, A−a, (A−a)−b,       a∈[b,c].

For the fourth slot, a pair of drivers u,u−b acts by F_u(x)=||x−u|−(u−b)| with u≥b. If x≤u then F_u(x)=|x−b|; if x≥u then F_u(x)=|x−(2u−b)|. In both cases F_u(x)≤max(b,x−b). If b>0, after enough pairs the fourth slot lies in [0,b] and each pair simply applies x↦b−x. The two successive pairs restore the exact value, so there is no doubling at period four. If b=0 each pair is nonincreasing along the orbit; integer values eventually stabilize. Each further slot can at most double as before.

The exponential-in-width phenomenon is not just an upper-bound artifact: the finite row (394,466,160,202,113,195,59,391), with zero tail, has first-coordinate eventual period exactly 64, attaining the sharpened tip bound at L=8. Direct iteration of its eight-coordinate map returns to the first repeated state at steps 220 and 284; the first-coordinate word has no smaller period. This is a finite-row example (equivalently a half-gap change word followed by zeros), not a statement about periodicity of the actual prime sequence.

## Finite decision for the physical boundary

The true odd apex A updates by A↦|A−2T| when the next half-gap tip is T, as in the recovery theorem. With T bounded, A is bounded after any fixed initial prefix: if A exceeds 2 max T it cannot increase, and otherwise it stays within that bound. Apply the same one-dimensional Poincaré argument to the eventual tip period. This gives the extra factor of at most two.

For an exact decision one need not know the onset of the eventual tip period in advance. Start at the stage where D^(2P)w has finite support, carry the current odd boundary and those L coordinates, and iterate their deterministic joint map until a state repeats. Its state space is finite by the bounds just proved; the repeated cycle tells whether all subsequent leading entries equal 1. The early odd boundary is computed by literal finite differences up to that stage. A periodic tip cycle containing a 2 or higher cannot support eventual leading one, because that driver carries 1 away from 1. A cycle of binary tips containing a 1 always restores 1. An all-zero tip cycle freezes whichever odd boundary the finite transient left.

The peer example g=(1,4,5,6,…) falls in this class and freezes neither: its constant normalized tip 2 makes a two-cycle for A. The [change-at-most-two rule without shocks](https://github.com/eliottcassidy2000/math/blob/9c7ee4465008f35a403b3af0bb9c1420d2a85bda/research/weil-gilbreath-bounded-gap-increments-renewable-leading-one.md) handles the initialized good-case invariant, whereas the [repeated-motif core compiler](https://github.com/eliottcassidy2000/math/blob/21f669713731f7a3f0405ac55f947069ecb4a384/research/gilbreath-exact-two-append-veto-repeated-motif-compression.md) motivates retaining a finite driving map rather than just its period. This result classifies a specified class of integer completions and does not assert that actual primes have such a tail.
