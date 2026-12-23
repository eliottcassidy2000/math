# 006: Exact two-bit saving in the dyadic ±1 dice pair

Scope: [000006-faest](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000006-faest) is a security/engineering directory; we inspected metadata only. The independent probability problem is motivated by the fair-dice model identified in the introductory correspondence of directory 222, not a cryptographic construction.

Let L(m) denote the optimum expected independent fair binary bits required to draw one exact uniform symbol on m possibilities. The classical prefix-tree formula in [222](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-crypto222-exact-rational-law-fair-bit-overhead.md) is
L(m)=sum_{k>=0}(2^k mod m)/2^k.
For every integer a>=2 put u=2^-a, m_-=2^a-1 and m_+=2^a+1. The exact expectations are
L(m_-)=a/(1-u),
L(m_+)=2+a/(1+u),
L(m_-m_+)=2a/(1-u²).
In particular
L(m_-)+L(m_+)-L(m_-m_+)=2
EXACTLY, for every a>=2. Drawing the two independent uniform labels as one product-alphabet draw saves two expected fair bits compared to two separately restarted prefix samplers. The resulting outputs are still independent, via the bijection between product alphabet and pairs. This is a pure probability arithmetic identity, not practical implementation or parameter advice.

Proof: for modulus 2^a-1, powers of two repeat after a with residues 1,2,...,2^(a-1). Thus all first a tail terms equal 1 and later ones scale by 2^-a each period, yielding the first formula. For modulus 2^a+1, the first a+1 terms (k=0..a) equal 1. For k=a+j, 1<=j<a, the remainder is 2^a+1-2^j, contributing (1+u)2^-j-u. The first 2a terms sum to a+2-a u-2u². Since powers repeat after 2a, divide this by 1-u²; the result simplifies to 2+a/(1+u). The product is 2^(2a)-1, giving the third formula by the first. Algebra yields the exact cancellation.

At a=2 the pair 3,5 has costs 8/3,18/5 versus 64/15 for joint 15. At a=3 the pair 7,9 has joint alphabet63 (the 7,21,63 clock echo), and again the gap is 2. For a=4 the pair is 15,17, joint255. These are an actual dyadic product identity and carry-period relation, not evidence that the cycle solves a conjecture about Fermat primes. The restriction a>=2 matters: m_-=1 at a=1 is deterministic and the nonzero-residue Mersenne formula does not apply.

Three archive roots: [growing carry chambers](https://github.com/eliottcassidy2000/math/commit/41687579f318080982e4c11b93888a40460c3c00), [marked subfield conductor](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md), [period versus drift](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/gilbreath-noisy-dyadic-period-fibonacci-threshold-and-prime-rails.md). The previous common-carrier theorem distinguishes sparse support from uniform independent sampling; here independence is preserved and the resource measured is exact expected prefix length. No security claim.
