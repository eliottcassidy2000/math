# Simultaneous composite-modulus Hamilton register compiler

Cycle 59/223, 000044 (source protocol excluded; manifest title only). Merge the repository's [full odd-modulus moving-root chart theorem](https://github.com/eliottcassidy2000/math/commit/42339323589d249ade7c186ea0aef7d2fbd93834) and [separate dyadic chart reachability](https://github.com/eliottcassidy2000/math/commit/f061f8702c7952610ceddcd4db558b050169e650), with the [all dyadic spine bits](https://github.com/eliottcassidy2000/math/commit/c3fad78d0b0e9dc3d2d202362f3c6b73e475405f). The new result is genuinely simultaneous, using a single actual chronological word and arbitrary odd-modulus K-chart state, not two unrelated reductions.

Use the existing rooted tournament operations
P:(h,e,u,g)→(h,0,2u,g);
K:(h,e,u,g)→(h−e+u,g,2u−g,g);
M:(h,e,u,g)→(h−e+u,h−e,h+u,h).
On the K-chart e=g put x=u−g and c=h−x. Genuine K states have g,c odd, x even. The fixed-root K step and chronological E=PK become
K:(c,x,g)→(c,2x,g);
E:(c,x,g)→(c−x,4x+2g,g).
Both are invertible over every odd modulus m because their determinants are 2 and 4. At the prime 2 E has the remarkable reset: v₂(x')=1 for EVERY genuine K-state, irrespective of the incoming depth.

## The mixed CRT compiler
Fix an odd integer m≥1, K≥1 (precision index; write K^s in its operation sense below), and prescribe an arbitrary final K-chart state modulo m, plus any odd scalar h target modulo 2^K. In fact we will also achieve x≡0 mod 2^K at the final state.

Let ℓ be the multiplicative order of 2 modulo m (take ℓ=1 if m=1). For each k=1,…,K−1 reserve the two alternatives
        K^(k−1) E      or      K^(k−1+ℓ) E.
They have EXACTLY the same action modulo m on the K-chart. Also reserve an initial E and a final K^R where R is a multiple of ℓ and R≥K. The whole word's map on the odd chart is now predetermined and invertible even before choosing its binary branches. By the existing all-odd-modulus theorem choose a starting actual K state whose reduction is the unique inverse image of the prescribed final odd chart state under that map. The case m=1 needs only the singleton. Perform the initial E to ensure v₂(x)=1.

At bit k, the two alternatives change c by −2^(k−1)x and −2^(k−1+ℓ)x. The first has valuation exactly k (toggles that bit), the second at least k+1 (leaves it), and both preserve all lower bits. Choose the branch that matches the desired bit of c. Both E's reset v₂(x)=1 for next stage. Inductively after the last choice c matches the desired odd scalar modulo 2^K. Finally K^R fixes c and makes x divisible by 2^K, so h=c+x has the desired dyadic value. The odd chart reduction was unaffected by all of the binary choices. All operations are actual positive words; no inverse is applied to an integer state.

Thus for EVERY positive modulus d, the Hamiltonian counts of this one grammar cover exactly the residue classes permitted by oddness: all classes if d is odd, all odd classes if d is even. More strongly one may prescribe all three K-chart coordinates over the odd part and the scalar plus wall x=0 over the dyadic part. Positive witness length is O(m³+K²+Kℓ), using the archived O(m³) initial odd reacher and the explicit bit schedule. This improves from separately reachable prime-power states to one coherent mixed scalar, albeit not full mixed chart state reachability. It also has a much shorter dyadic word bound than the previous O(2^K) full-chart compiler when only the scalar is needed.

## Structural meaning
Odd coordinate inverses exist because the chosen two branch words differ by a common period, while the prime-2 reset supplies exactly one marked fresh bit. This is an instance of the user's desired ordered-transport mechanism with an actual finite CRT gluing, not a proof of positive-integer surjectivity beyond residue tests. In view of the separate subpower exact-spectrum result for the single spine, one should next retain a magnitude tariff alongside such coherent residue transport.

## Archive roots
- [Odd-modulus full chart and inverse wall](https://github.com/eliottcassidy2000/math/commit/42339323589d249ade7c186ea0aef7d2fbd93834), essential supplying state.
- [Prime-two moving-root chart theorem](https://github.com/eliottcassidy2000/math/commit/f061f8702c7952610ceddcd4db558b050169e650), earlier states separately over powers of two and moduli with exactly one factor of two.
- [Pollock prime-to-six torsion and transported dyadic inverse](https://github.com/eliottcassidy2000/math/commit/874a1421963bfb40148865eab2102589ad621f2b): shared marked reference rather than separately rounded origins.
- [Noncommuting root-interface transfer](https://github.com/eliottcassidy2000/math/commit/2aea58eb48e60b19bf46ca4df123b99b056b6fb5) is a separate root-moving construction to compare for integer magnitude control.
No claim that the full [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) follows from congruence saturation.