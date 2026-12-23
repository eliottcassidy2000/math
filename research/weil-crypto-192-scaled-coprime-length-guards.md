# Three scaled guards suffice for a cubic length horn

**PROVED (independent elementary arithmetic lemma).** Read [crypto-notes 000192, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000192-word-equations-length-undecidable/README.md). Its word-border horn supplies a nonlinear upper bound; four consecutive divisibility constraints isolate a square. Here is a different guard family requiring only three if the horn has a known cubic constant. This is not a verification or replacement of the word-equation proof.

## Exact three-guard theorem

Let C>0 be fixed, A a power of two with A³>C, and u≥1. For 0≤v≤C u³, the three constraints

    (Au+j) | (Av+ju),  j=1,3,5

hold if and only if v=u² (provided the square is within the bound). Indeed gcd(A,Au+j)=1 because A is a power of two and j is odd. Subtract u(Au+j) to obtain A(v−u²). The three odd divisors are pairwise coprime: any common divisor divides 2 or 4. Consequently the possible v are exactly u² mod P=(Au+1)(Au+3)(Au+5), including negative v if unconstrained. Since P>A³u³>Cu³ and P>u², no other nonnegative candidate lies in the horn.

Both arguments of each divisibility test are affine in u,v. Thus this substitution does not require raising a variable to a power on the length-constraint side. The square needs only three word-divisibility gadgets in this isolated arithmetic layer; the upper-bound gadget is still essential. No claim about the resulting number of variables or preserving the source's occurrence restrictions without checking its full construction.

## General fixed-degree theorem

Fix integers h≥2 and 1≤d≤h, C≥1. Take M=2(h−1)! and A=M^k with A^h>C. Use j_i=1+iM (0≤i<h), with moduli m_i=Au+j_i. Every prime dividing a pairwise difference j_i−j_l divides M, but m_i≡1 modulo each such prime. Hence the m_i are pairwise coprime and each is coprime to A. The affine length tests

    m_i | (A^d v−(−j_i)^d)

are equivalent to v≡u^d mod ∏m_i, because Au≡−j_i. Their period is greater than Cu^h and u^d. In 0≤v≤Cu^h they isolate u^d exactly. If negative constants occur in the dividend, take u sufficiently large or place the constant on the opposite side of an equality of nonnegative length variables. This is an arithmetic statement about signed affine divisibility.

Sharpness within fixed affine-modulus guards: if each of r divisibility tests has divisor a_i u+b_i of size O(u), and a dividend affine in v with coefficients depending only on u, its solution fiber in v is either empty or a single congruence of period dividing |a_i u+b_i|. If all tests accept u^d, their common fiber contains u^d + L, L≤∏|a_i u+b_i|=O(u^r). When C>1 and r<h, this second nonnegative value is eventually <Cu^h. Thus h guards are necessary in this model, regardless of their constants. The lower bound does not apply to nonlinear divisors, additional word-order conditions, or an arbitrary multi-variable construction.

## Archive links and peer

* [Fermat two-sign state](fermat-double-sign.md): a planned collapse is not forced by the modulus; here the deliberately coprime guards force the whole fiber, and expose exactly the missing global height bound in Fermat work.
* [Guarded Fibonacci decimal sidecar](ferrers-decimal-width-fixed-sidecar.md): local width fibers can share an auxiliary reading; pairwise coprime periods here make the joint fiber interval singleton, not merely each local fiber small.
* [Collatz harmonic defect](../07-reflections/collatz-rapidity-defect.md): the exact telescoping additive defect supplies a different possible real-height budget, but it is conditional on termination. It cannot presently be used to isolate every Collatz branch.
* Peer [all-depth unsigned Rule30 prefix quotient](https://github.com/eliottcassidy2000/math/commit/58218ba2d93810db06cfe2339d916d5d22e957e2): quotient size/period describes the full inverse image, not uniqueness of the original state. The present guard product is a lifting period and the horn cuts it to one point. A fixed-center Rule30 bound and a uniform actual-prime Gilbreath bound remain absent.

Exact arithmetic replay: h=2..6, u=1..70, d=1..h, M=2(h−1)!, A=M²; 10,850 pair-coprimality and congruence checks at target, ±period, adjacent point, zero, and height endpoint. Proof covers arbitrary parameters. No new proof of Collatz, Gilbreath, Fermat primality, or the planar Jacobian conjecture.