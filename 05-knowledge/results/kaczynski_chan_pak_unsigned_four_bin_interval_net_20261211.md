# The unsigned four-bin tournament selector fills a normalized interval

Hadamard's unbounded physical +2 port alphabet has an interval of limiting unsigned heights, not just a sparse coded family. The key is that **the two height ranges after either next letter always overlap**. This gives an explicit approximating selector and increases the fixed-order packing rate from 2^(N/12) to Ω((4/3)^(N/2)).

Use the ten-vertex seed, the two additional port types A,B, and the exact unsigned read from [Hadamard's exponential packing](https://github.com/eliottcassidy2000/math/commit/ec3ba6bbd68155faacf87ec9187d95e93176f524). An N-vertex tournament has n=N−10 prefix-chain vertices. Write λ=3/4. For a word w of length d and B^s with d+s=n at its end, that proof gives
\[
 |4^{-n}H(wB^s)-2832(P_1(w)+P_2(w))|\le91050\lambda^s,
\]
where P_f is the probability that each of f specified bins has first arrival A within w, when every position chooses one of four bins uniformly and independently. Those counts come from a single literal +2 switch and produce strong tournaments.

Extend P_f continuously to infinite words. Write F=P_1+P_2. If one changes the ith letter from B to A, P_1 increases by exactly u_i=(1/4)λ^(i−1); P_2 increases by between zero and 2u_i, by considering the chance that position i is the first arrival in either specified bin. These bounds hold uniformly over all other bits. For words with a fixed prefix, monotonicity gives minimum with an all-B tail and maximum with an all-A tail. At the next position i:
- changing it from B to A with the all-B tail increases F by at most 3u_i;
- leaving it at B and changing the later tail to all A increases F by at least Σ_(j>i)u_j=3u_i.

Thus the envelope intervals of the B-child and A-child overlap, and their union is the parent interval. Every target in the parent envelope can be followed recursively down one of the two children. Their diameters tend to zero, at most 3λ^d after d letters. At the root the endpoints are 0 (all B) and 2 (all A), since each specified bin is eventually visited almost surely. Hence the exact infinite image is the entire interval [0,2]. There is no gap in the normalized limit.

**Deterministic selection.** For f≤2, track which of the f bins are already started by A, with one extra absorbing failure state for first arrivals B. This finite probability recursion gives both endpoints after a prefix: a B-tail succeeds only if all f bins have started, whereas an A-tail succeeds from every nonfailed state. One can therefore select a child containing the desired height by an exact finite prefix update.

**Finite packing.** Take d=floor(n/2), s=n−d. For any y∈[0,5664], choose d letters in the envelope recursion for F-target y/2832. Continuing with B gives an F difference at most 3λ^d. The finite tournament consequently has
\[
 |4^{-n} H-y|\le (8496+91050)\lambda^d .
\]
In a fixed subinterval of positive length choose target heights spaced by four times this error. For all sufficiently large n the chosen actual H differ by more than two (since 4^nλ^d grows exponentially). The physical +2 pairs are disjoint and number Ω((4/3)^(N/2)), with base-2 exponent log₂(4/3)/2=0.207518... per vertex. This gives an interval net at its stated mesh, not consecutive integer coverage or the Chan–Pak conjecture.
