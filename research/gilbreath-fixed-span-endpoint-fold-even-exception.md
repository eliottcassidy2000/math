# Fixed-span endpoint lifts: the exact even exception

[Euler's span-preserving odd lift](https://github.com/eliottcassidy2000/math/blob/4587d48cd168cfd3f6174a9c5e6021d071512b8f/research/euler-gilbreath-fixed-span-two-boundary-odd-apices.md) uses opposite endpoint rails. For the same two-ended experiment there is a complete formula, including equal endpoint parities. The even apex is rigid except for a precise frozen exterior profile, where it can grow arbitrarily despite fixed span and ordered parity within each experiment.

Take any parity word of length n≥3, rails h and h+m with m odd, and choose h large enough to keep all lifts positive. Move the first entry inward by an even δ with 0≤δ≤m−1, and change the last entry by the opposite signed amount. If the endpoint rails are opposite both movements are inward; when they are the same the last movement is outward. Write ε for the Pascal apex of the ordered parity word. Then the exact integer apex is
```
2δ           if the endpoints have the same parity and every core bit is opposite;
|m−2δ|       if ε=1;
0            otherwise.
```
The exceptional first case always has ε=0. In particular with equal endpoint bits one is not forced to abandon fixed span in order to realize all odd heights, and for a word of form b,(1−b)^(n−2),b the same baseline span supports all multiples of four from zero to 2(m−1). The cap may include the outward rail shift; no claim of a minimal cap for equal endpoints is made.

## Two boundary folds and the unswitched exterior

The last comparison is the absolute difference of the two terminal boundary folds, as in [Hadamard's two-ended formula](https://github.com/eliottcassidy2000/math/blob/35d94855b51b4704906e458495578f180ada8518d/research/hadamard-gilbreath-two-ended-euler-fold-fence.md). Every fixed core value after one difference is 0 or m. An inward boundary starts at δ or m−δ, and folding against 0 or m keeps it in that pair. Its terminal parity fixes which value it has, because only δ is even.

An outward boundary starts at δ if its adjacent core bit agrees, and at m+δ if it disagrees. In the latter case it remains exterior until its first fold against m, when it enters at δ; it then follows the same internal pair. Hence it can still finish exterior only if its initial neighbor was opposite and every nontrivial rightmost difference of the fixed core is zero. This happens exactly when the core is constant on the opposite rail. To see the converse, reduce the fixed 0/m diagram to bits by dividing by m. The rightmost Pascal differences form a triangular system, with coefficient one on the next earlier bit. If all these differences vanish then by induction each newly exposed bit equals the last bit. In this frozen case the inward fold has terminal value m−δ, as its own core is opposite and constant, and the outward fold is m+δ. Their final difference is 2δ.

In every other case both terminal folds lie in {δ,m−δ}; their parities agree precisely when ε=0, which proves the two remaining rows. The length-one core is included in the argument. Direct absolute-difference replay checked 294,624 choices of word, odd m≤15 and even δ in the indicated range.

The span is fixed because the endpoint increments cancel. If these are half-gaps, the intermediate modeled integers shift by the same signed 2δ and the last modeled integer does not move. Hence requiring δ to be a multiple of lcm(2,W) preserves all ordered residues modulo 2W in either case. This is a synthetic lift, complementary to [Shannon's separately fixed endpoints and histogram swap](https://github.com/eliottcassidy2000/math/blob/c74f49c6335f943819ef6048246d02e46fee47e5/research/shannon-gilbreath-cap-four-marked-swap-and-heat-automaton.md); neither is a consecutive-prime construction.
