# The zero plateau has an exact quadratic tail even with a named start

Contrast the [positive four-gap cubic marked tail](https://github.com/eliottcassidy2000/abstract-structures/blob/efd3ec8aa0401d530366428e9af08ce78002dbc4/abstract-concepts/gilbreath-positive-four-gap-marked-phase-cubic-tail.md) with the [zero-alternating rail](https://github.com/eliottcassidy2000/math/blob/aa2832bf192eba434ce262700ee924775925106b/research/gilbreath-zero-alternating-plateau-exact-next-prime-phase-law.md). Fix an odd prime p not dividing t=h+b, one physical starting phase j modulo four, and a requested window length L half-gaps. Let the shape vary through k=−h/(2t) mod p and the starting prime residue vary through F_p. Out of p² shape/start choices, **exactly**

    floor(max(0, 2p−1−L)^2/4)

avoid p at every endpoint. The answer is independent of the marked phase, including phase zero. At the ceiling L=2p−3 there is exactly one surviving choice per phase. At slack s=2p−3−L the count is floor((s+2)^2/4), a quadratic, not cubic, tail. This is local wheel geometry.

For a fixed k put v=4k+1 modulo 4p. The forbidden endpoints are F(v)={0,v,2v,v+2p} modulo 4p. Translating by −v gives the symmetric hit set {0,2p,±v}. Set u=min(v,4p−v); as k varies, u runs through all odd 1≤u≤2p−1 exactly once. Pair u<p with 2p−u. The two v values satisfy v'≡2p−v modulo 4p, and F(v')=−F(v): they are mirror shapes.

In the u<p shape the two long gaps of length 2p−u run from u to 2p and 2p to 4p−u in the centered chart. Their physical left phases are 1+u and 3 modulo four; their mirrored copies have left phases 1 and u−1 because the right phases in the original were 3 and 1−u. Thus these four left phases exhaust all four residues (u is odd). The same is true of the short gaps, taking the unused left phases in each word. For the unpaired u=p shape the four equal gaps of odd length p have left phases exhausting all four as well. For any gap length g, the L-window can start at offsets 1,…,g−L−1 after its left forbidden endpoint. Each offset then gives exactly one way per marked phase across the four corresponding gaps. Summing over all odd g=1,3,…,2p−1 gives the stated square-floor formula.

At fixed t invertible modulo each prime of a chosen wheel, these shape/start pairs are physical h and starting-residue choices; each per-phase count multiplies across primes by CRT without changing which phase was marked. This is not a claim of independence or a probability law for actual primes. Exhaustive modular replay verified every marked-phase count for 666 prime/length pairs through p=47.
