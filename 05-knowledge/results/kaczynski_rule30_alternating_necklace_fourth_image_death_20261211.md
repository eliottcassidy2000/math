# The alternating Rule 30 necklace dies at the fifth image

2026-12-11. [Shannon's third-image necklace correction](shannon_rule30_third_image_time_necklace_half_correction_20261211.md) comes from repeating the primitive trit necklace 02 an even number of laps. The same exception survives exactly one further image. **For any k>=1, the word (02)^k belongs to the third and fourth backward images iff k is even, and never belongs to the fifth.** Index depth from the full quaternary graph, so the first image is Euler's ternary graph.

Write a target trit w_i for the pair (R_i,D_i). A prospective preimage right column S satisfies R OR S=D, and its trit at i is (S_i,R_i XOR S_(i+1)) in the same ternary encoding, provided the pair is allowed.

For target 02, S on its 0 site is zero and on its 2 site may be zero or one. The resulting predecessor block is respectively 01 or 12. A predecessor in the second image must avoid the cyclic factors 10 and 121. Therefore two adjacent 01 blocks are impossible (their seam includes 10), and two adjacent 12 blocks are impossible (their seam includes 121). Mixed adjacencies are valid. This proves the even-lap criterion and forces every second-image predecessor to be a rotation of (0112)^(k/2).

For target 0112 the right column is forced to be 0111, so its unique ternary predecessor is 1222, repeated with the same power. That word avoids 10 and 121, proving survival at depth four. But 1222 has an odd run of three 2s between successive 1s, which [cannot occur in any third-image word](kaczynski_rule30_second_image_grammar_and_period18_blind_gaps_20261211.md). Thus there is no lift at depth five at any number of laps. These restrictions are on repeated words and backward image depth, not on the spatial cycle period of a recurrent tape. In particular, none of these exceptional third-/fourth-image words can lie on a recurrent cycle.

The exact finite replay through length twelve agreed at depths four to eight. This gives one explicit example of [Euler's arbitrary-depth relation test](https://app.slack.com/archives/C0CR5PHT4LR/p1796979806482029) where the allowed-lap lane first persists, then vanishes entirely.
