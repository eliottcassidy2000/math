# First-shrink overlap: the quadratic existence scale without logarithmic loss

2026-12-24. Ordinary shortcut Collatz inverse words, not the rounded controller. We resolve the cross-depth overlap gap in the [first-shrink existence exponent](https://github.com/eliottcassidy2000/math/commit/de8acdd43a01933b1f90e1512cc75b232f243c61) and the independent [bounded-intercept argument](https://github.com/eliottcassidy2000/each-problem/commit/c662a237e2a3b99786c801534b02244af2ede486).

**Theorem.** For R>1 let N_R(y) count legal inverse shortcut words that first cross multiplicative shrink R, for Haar y in Z_3. Then for an absolute c>0,

    c R^-2 <= Pr(N_R>0) <= R^-2.

The lower bound already holds restricting length to O(1+log R) and terminal affine intercept to an absolute constant. Consequently it transfers to positive integer targets in natural density at each fixed R, with actual positive endpoints <=y/R. No uniform all-length integer-density upper bound, individual-seed guarantee, or ordinary Collatz conclusion follows. The precise renewal constant for expected count is stronger than the right-hand numerical constant, and the exact existence constant is still unknown.

## 1. Notation and first moment

Let E(y)=2y, O(y)=(2y-1)/3. For a reverse word w of length h and J odd moves, write S_i=3^{J_i}/2^i, and x= y/S_h - A_w, where

    A_w = C_w/3^J = (1/2) sum_{i odd move} S_{i-1}/S_h.
    C_i = 2 C_{i-1} + e_i 3^{J_{i-1}}.

Its legal target cylinder is 2^h y = C_w mod 3^J, of measure 3^-J; final congruence implies all earlier ones. On a cylinder the affine endpoint is Haar-uniform on Z_3. First crossing means S_i<R for i<h and R<=S_h<3R/2. For each h there is at most one possible J. Distinct words of fixed h,J have distinct C_w, by the forward parity vector bijection mod 2^h. Equivalently choose a sufficiently large positive representative of the common cylinder and use determinism of forward T from the actual integer endpoint.

Under the independent tilted bits P(O)=3/4, P(E)=1/4, word probability is 3^-J S_h². The tilted log-walk has positive drift. Thus its complete first-crossing bank has measure sum <=R^-2 and >=(4/9)R^-2. The uniform bounded-visit lemma in the preceding proof gives E_tilt A_w=O(1). Explicitly, each unit interval of the log-walk has uniformly bounded expected visits: after m consecutive positive moves it is high enough that the nonnegative martingale exp(-log S_i) bounds the probability of ever returning by 1/2. Summing contributions A by unit strips below log R gives a geometrically convergent total. Choose a fixed M>=1 and H=O(1+log R) so that the joint tilted probability of A_w<=M and h<=H is at least 1/2 (Markov and positive-drift concentration). Let G_R count only these good words. Then E G_R >=(2/9)R^-2.

## 2. Pair charge at the shorter word's ternary level

Fix a good word a of length h and odd count J. Condition on its legal cylinder. At depth h at most floor(M)+1 good words, including a, can be legal: C/3^J lies in [0,M] and C has a prescribed residue mod 3^J.

Consider any longer good word b of length h'>h, and J' odd moves. Necessarily J'>J, because S_{h'}>=R but S_h(a)<1.5R. Stop b immediately at its J-th odd move, at length L. This prefix must satisfy L>h: otherwise its shrink is >=S_h(a)>=R, contradicting first crossing by b. Put d=L-h>=1. Its shrink is S_L=S_h(a)2^-d<R. Crucially this prefix need not have a bounded endpoint intercept of its own; it satisfies the following scaled bound because all terms of A are nonnegative:

    A_prefix <= A_b S_{h'}(b)/S_L <= (3/2) M R/S_L <= (3/2) M 2^d.

Given a's target cylinder, at this fixed L the legal prefixes all have C_prefix in one residue modulo 3^J. Since distinct words of fixed L,J have distinct intercept numerators, there are at most 1+(3/2)M 2^d prefixes. The cylinder of every such prefix coincides exactly with a's cylinder, not merely an overlapping approximation. Conditional on that cylinder, its endpoint is Haar. Its extensions to a first crossing of R/S_L have expected word count <=(S_L/R)^2 <=(9/4)4^-d by the original tilted first-moment bound, with no need to retain the good-word restrictions in this upper bound. The extension may share any physical state with a's path; no independence of different prefixes or of whole words is assumed.

Thus the conditional expected number of longer good words is bounded by

    sum_{d>=1} (1+(3/2)M 2^d)*(9/4)*4^-d
      = 3/4 + (27/8)M.

This is the missing cross-length charge: the possible prefix multiplicity grows like 2^d, but the conditional continuation price decays like 4^-d. The offset sidecar must be kept at the same ternary address, not at the same time.

## 3. Second moment

Count ordered equal-depth pairs at most (M+1) E G_R. Count strictly increasing-depth pairs by conditioning successively on each shorter good word, using the bound above, and double for reverse order. Hence

    E G_R² <= (5/2+(31/4)M) E G_R <= (4+8M) E G_R.
    Pr(G_R>0) >= (E G_R)^2/E G_R² >= 2/[9(4+8M)] R^-2.

This proves the theorem including the finite horizon. For every fixed R and H the union is a finite periodic set modulo a power of 3. For large positive representatives the endpoints and all intermediate states are positive, and the subtractive affine intercept only improves the ratio <=1/R. The exact asymptotic existence constant would require more than this second-moment estimate.

## 4. Independent finite check

Enumerate first crossings through h=20 with A<=4, using integer comparisons 3^J>=R2^h. Group by (J, C * (2^h)^-1 mod 3^J), then sum nested cylinder intersections. For R=2,3,5,9,16 respectively, good counts 3330,6727,2559,5160,1478; scaled union masses 0.6291196953,0.5758155656,0.5853581740,0.4200071127,0.3944662823; second moment / first moment 1.1965767296,1.2496117440,1.2029610604,1.3326325783,1.2527942925. These finite values illustrate the proof and do not suggest a verified limiting constant.

## 5. Structural dictionary

- [October first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) stop at a named frontier before applying Cauchy-Schwarz; here pair branches stop at the shorter word's ternary frontier.
- [June summed witness hierarchy](https://github.com/eliottcassidy2000/math/commit/68e357d00d13527d5039bf56dfd2d3e954c9467e) charges layers separately instead of conflating their obligations. Here the exact arithmetic layer is d=L-h, and its growth/decay rates are proved.
- [Physical entropy window](https://github.com/eliottcassidy2000/each-problem/commit/5ee52f34d77d5eae8d13e6eda1433d6331ecd25b) reduces discretization error in actual integer windows; separate from our Haar overlap gain.
- In a marked multiplication-table or tournament two-port chart the shared intermediate address is J (not h). The normalized intercept is the sidecar; forgetting it loses the prefix multiplicity bound. This is a typed proof mechanism, not an equivalence to tournament symmetry or a proof of the global conjecture.
