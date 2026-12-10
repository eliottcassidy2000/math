# Exact adaptive and nonadaptive costs for one dyadic scalar coefficient

December 10, 2026. Let \(Q=2^J\), let one weight \(w\) range over a known interval of \(Q\) consecutive integers, and let \(S=X^2+YZ\bmod Q\) with independent uniform inputs. An exact probe returns \(\phi_Q(P(w))=\mathbb E e_Q(P(w)S)\), including phase. Here \(P\) may be chosen after previous replies in the adaptive model. For integral affine \(P\), the optimal worst-case number of probes is
\[
\boxed{\text{adaptive}=\lceil J/3\rceil,\qquad
       \text{nonadaptive}=Q/8\quad(J\ge3).}
\]
For integer-valued polynomials of degree at most \(d\ge1\), the adaptive lower bound is
\[
 \left\lceil\frac{J}{3+\lfloor\log_2 d\rfloor}\right\rceil.
\]
Moreover, even with the [binomial quadratic repair](dyadic_scalar_integer_valued_quadratic_decoder_20261210.md), nonadaptive degree-two queries still need at least \(Q/32\) probes for \(J\ge6\). So the mark repairs identifiability without collapsing the distinction between choosing a probe before or after knowing the low digits.

## Scalar phase lemma

For \(P(w)\ne0\bmod Q\), strip its valuation and write its remaining unit as \(u\) at conductor \(2^k\). The \(YZ\) factor is \(2^{-k}\); the quadratic sum depends only on \(k\) and \(u\bmod8\). For a direct proof let \(G_k(u)=\sum_{x\bmod2^k}e_{2^k}(ux^2)\). For \(k\ge4\), odd \(x\) cancel under translation by \(2^{k-2}\) and the even sum is \(2G_{k-2}(u)\). The bases are \(G_1=0\), \(G_2=2(1+i^u)\), and \(G_3=4e_8(u)\) for odd \(u\). At conductor 1 the factor is 1. In particular \(\phi_8\) is injective on the eight arguments: conductors 1, 2, 4 and 8 give distinct magnitudes, with all arguments within either of the last two conductors separated by phase.

## Adaptive adversary and affine upper bound

Maintain an entire candidate congruence class \(w=a+2^r t\) in the known interval. Each adapted query, restricted to this class, is an integer-valued polynomial \(\sum_{i=0}^d c_i\binom ti\) with integers \(c_i\), by forward differences. Factor \(2^g\) from the coefficients until one is odd; if they were all divisible by \(Q\), the query was already constant. The resulting primitive polynomial \(F\) is odd at some \(t_0\in\{0,\ldots,d\}\) by triangularity of the evaluation matrix on those sites. With \(H=3+\lfloor\log_2d\rfloor\), \(F(t+2^H)\equiv F(t)\bmod8\): Vandermonde's translation identity applies and \(v_2\binom{2^H}{i}=H-v_2(i)\ge3\) for \(1\le i\le d\). Thus on \(t\equiv t_0\bmod 2^H\), the reply is constant by the phase lemma, since both the valuation and mod-eight normal unit are fixed. As long as \(J-r\ge H\), this leaves a nonempty full class of depth \(r+H\). If \(k<\lceil J/H\rceil\), the adversary can make \(k\) replies and still leave at least two candidates. This proves the lower bound including degree 1.

For the affine upper bound, if \(a\bmod2^r\) is already known, use \(\phi_{2^{\min(3,J-r)}}((w-a)/2^r)\), implemented as an affine query at \(Q\) by multiplying \(w-a\) by \(2^{J-r-\min(3,J-r)}\). The scalar map at mod 8, 4, or 2 is injective, so the next three bits (or the last one or two) are obtained in one step.

## Nonadaptive coverage

An affine query \(P(w)=aw+b\) cannot distinguish an antipodal pair \(w,w+Q/2\bmod Q\) if \(a\) is even. If \(a\) is odd, it can separate such a pair only in the unique coset \(aw+b\equiv0\bmod Q/8\): otherwise the arguments have the same valuation and stripped unit mod 8. There are eight weights and four antipodal pairs in that coset, so at least \(Q/8\) queries are necessary. To attain that bound query \(P(w)=w-u\) for each \(u\bmod Q/8\). Exactly one probe has conductor at most 8, identifiable from its magnitude (including the conductor-two zero); it then gives the remaining three bits via its complex value.

For the degree-two lower bound, write \(P=A+B w+C\binom w2\). If \(C\) is even, \(P\) is an ordinary quadratic. Only an odd linear coefficient can separate antipodes, because the square term differences are divisible by \(Q\); the near-root set \(P(w)\equiv0\bmod Q/8\) then contains at most 16 sites by unique lifting on each of the two parity classes (the derivative is odd). If \(C\) is odd, the difference at antipodes is divisible by \(Q/4\), using the true representatives. By the phase lemma a separating pair must lie in \(P(w)\equiv0\bmod Q/32\). This is \(2P(w)\equiv0\bmod Q/16\); the linear coefficient of \(2P\) is \(2B-C\), odd, so again each root lifts uniquely on one of the two parity classes. The set has at most \(2\cdot16=32\) sites and contains both ends of every pair this probe separates. Covering all \(Q/2\) antipodal pairs takes at least \(Q/32\) queries. The claim is a worst-case limitation for *exact linear-in-S Fourier readings*, not an information bound for arbitrary observations of the latent input variables.
