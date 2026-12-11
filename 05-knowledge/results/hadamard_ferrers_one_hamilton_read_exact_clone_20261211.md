# One Hamiltonian reading recovers the diamond-invisible Ferrers fiber

Let a rooted zero-diamond board be normalized at its anchor as a source. The remaining two ordered rails interleave in one transitive order. Call its word W, with t letters L and t letters R, and let r be the last R. Keep this rail order and the labels. Add a new apex s with s→L and R→s. Replace r by a transitive block of m copies with identical external contacts. The old anchor can remain as a source without affecting counts. Write H_m for the number of Hamiltonian paths.

**Claim.** The two physical readings H_1 and H_2 recover W with only one clone added. A single H_(2t+1) also recovers W, on 4t+1 vertices excluding the optional old source. Thus no quadratic number of vertices is needed for one integer read. This is a different observation model from one-bit sentinel diamond assays.

## Exact path count

Any Hamiltonian path is an increasing subword, then s, then its increasing complementary subword. The two endpoint cases contribute one each if the first rail vertex is L or the last is R, respectively. With both subwords nonempty, the last letter before s must be an R and the first after s an L. If that R precedes that L in the rail, they must be adjacent, and there is one path. Otherwise fix an L at i before an R at j. Letters before i and after j are forced, and the letters strictly between can independently belong to either subword. This contributes 2^(j-i-1).

Cloning the last R changes neither the endpoint and adjacent-case contributions nor any term ending at an earlier R. There is no later R. For an L with d letters between it and the first copy of r, the terms ending at the successive copies contribute 2^d(1+2+...+2^(m-1)). Consequently

    H_m = C + (2^m-1)Q,     Q = sum_{i<pos(r), W[i]=L} 2^(pos(r)-i-1).

In particular (H_2-H_1)/2 = Q. The binary digits of Q from low to high read the prefix before r in reverse, with L=1 and R=0. To restore leading zero bits of the usual binary display, read low to high until the bits are exhausted AND t-1 zeros have been read. Then reverse; append r and the remaining L letters. No orientation or cyclic phase ambiguity remains. For LRLR, Q=5, H_1=9 and H_2=19.

For a single read, put D=C-Q=H_1-2Q, so H_m=2^m Q+D. Each subset before s yields at most one path and not every subset is legal (a singleton L before s never is), so H_1<2^(2t). Also Q<2^(2t-1). Thus |D|<2^(2t). Take m=2t+1 and round H_m/2^m to the nearest integer to get Q, with no tie. All clone sizes and contacts are fixed by t and the named last rail vertex, not by its unknown position in the interleaving.

## Target-directed converse

Every nonnegative integer q is the slope Q of some balanced two-rail board. Read its binary word with 1=L and 0=R, choose t at least its number of ones and strictly greater than its number of zeros, pad on the left with R to make t-1 R's in the prefix, then append the last R and enough L's to balance. For zero the prefix can be all R. Hence any prescribed nonnegative even difference 2q is attained by one transitive clone, and the surrounding path counts retain the marked affine profile C+(2^m-1)q. This supplies absolute control of the change, not independent control of the lower count C+q; it does not settle Chan–Pak.

[Replay](https://github.com/eliottcassidy2000/math/blob/9118330c3993cd2479b446876ce83824dc146087/03-artifacts/scripts/hadamard_ferrers_hamilton_clone_replay_20261211.cjs): all 350 words through t=5; uninflated and once-cloned counts checked by independent subset DP, 3,228 rail positions decoded by the single-read formula. The t=1 example also includes the no-inversion zero-slope board. This extends the seminar's local Ferrers sentinel observations using a nonlocal spanning-path read rather than revisiting the parity-probe bound.
