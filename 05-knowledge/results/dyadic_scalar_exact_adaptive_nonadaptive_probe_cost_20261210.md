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
Moreover, nonadaptive integer-valued quadratic complexity is **exactly \(Q/16\) for \(J\ge5\)** (twice as efficient as affine but still exponential in the bit length). No denominator is needed to attain this optimum. So the mark repairs identifiability without collapsing the distinction between choosing a probe before or after knowing the low digits.

## Scalar phase lemma

For \(P(w)\ne0\bmod Q\), strip its valuation and write its remaining unit as \(u\) at conductor \(2^k\). The \(YZ\) factor is \(2^{-k}\); the quadratic sum depends only on \(k\) and \(u\bmod8\). For a direct proof let \(G_k(u)=\sum_{x\bmod2^k}e_{2^k}(ux^2)\). For \(k\ge4\), odd \(x\) cancel under translation by \(2^{k-2}\) and the even sum is \(2G_{k-2}(u)\). The bases are \(G_1=0\), \(G_2=2(1+i^u)\), and \(G_3=4e_8(u)\) for odd \(u\). At conductor 1 the factor is 1. In particular \(\phi_8\) is injective on the eight arguments: conductors 1, 2, 4 and 8 give distinct magnitudes, with all arguments within either of the last two conductors separated by phase.

## Adaptive adversary and affine upper bound

Maintain an entire candidate congruence class \(w=a+2^r t\) in the known interval. Each adapted query, restricted to this class, is an integer-valued polynomial \(\sum_{i=0}^d c_i\binom ti\) with integers \(c_i\), by forward differences. Factor \(2^g\) from the coefficients until one is odd; if they were all divisible by \(Q\), the query was already constant. The resulting primitive polynomial \(F\) is odd at some \(t_0\in\{0,\ldots,d\}\) by triangularity of the evaluation matrix on those sites. With \(H=3+\lfloor\log_2d\rfloor\), \(F(t+2^H)\equiv F(t)\bmod8\): Vandermonde's translation identity applies and \(v_2\binom{2^H}{i}=H-v_2(i)\ge3\) for \(1\le i\le d\). Thus on \(t\equiv t_0\bmod 2^H\), the reply is constant by the phase lemma, since both the valuation and mod-eight normal unit are fixed. As long as \(J-r\ge H\), this leaves a nonempty full class of depth \(r+H\). If \(k<\lceil J/H\rceil\), the adversary can make \(k\) replies and still leave at least two candidates. This proves the lower bound including degree 1.

For the affine upper bound, if \(a\bmod2^r\) is already known, use \(\phi_{2^{\min(3,J-r)}}((w-a)/2^r)\), implemented as an affine query at \(Q\) by multiplying \(w-a\) by \(2^{J-r-\min(3,J-r)}\). The scalar map at mod 8, 4, or 2 is injective, so the next three bits (or the last one or two) are obtained in one step.

## Nonadaptive coverage

An affine query \(P(w)=aw+b\) cannot distinguish an antipodal pair \(w,w+Q/2\bmod Q\) if \(a\) is even. If \(a\) is odd, it can separate such a pair only in the unique coset \(aw+b\equiv0\bmod Q/8\): otherwise the arguments have the same valuation and stripped unit mod 8. There are eight weights and four antipodal pairs in that coset, so at least \(Q/8\) queries are necessary. To attain that bound query \(P(w)=w-u\) for each \(u\bmod Q/8\). Exactly one probe has conductor at most 8, identifiable from its magnitude (including the conductor-two zero); it then gives the remaining three bits via its complex value.

## Exact quadratic cost

For the lower bound, write \(P=A+B w+C\binom w2\). If \(C\) is even, \(P\) is an ordinary quadratic. Only an odd linear coefficient can separate antipodes, because the square term differences are divisible by \(Q\). The near-root set \(P(w)\equiv0\bmod Q/8\) contains at most 16 sites by unique lifting on each parity class (the derivative is odd). If \(C\) is odd, the difference at antipodes has valuation \(J-2\), regardless of the true representatives. At valuation \(v\le J-5\) of the argument, the stripped change is divisible by 8; at valuation \(J-4\) the stripped change is divisible by 4, which still leaves the conductor-16 phase unchanged (even conductor exponent). Thus separation still requires \(P(w)\equiv0\bmod Q/8\). The equivalent condition \(2P(w)\equiv0\bmod Q/4\) has at most eight sites, again by unique lifting on each parity class. In all cases at most eight antipodal pairs can be separated by one probe.

To attain \(Q/16\), put \(R=Q/8\) and query \(P_u(w)=(w-u)(w-u-1)\) for the even residues \(u=0,2,\ldots,R-2\). Exactly one such probe has conductor \(\le8\): its roots mod \(R\) are \(u,u+1\). Its output fixes \(P_u(w)/R\bmod8\). On each of those two root classes the odd derivative makes this quotient a bijection of the eight lifts, so two candidates remain. They are paired by reflection \(w'=2u+1-w\bmod Q\). There is another index \(v=u\pm R/2\) in the chosen list when \(J\ge5\); take the sign bringing it into range. On both candidates,
\[
 P_v(w)=P_u(w)+(v-u)(2u+1-2w)+(v-u)^2
\]
has valuation \(J-4\): the middle multiplier is odd, and \(P_u(w)\) and \((v-u)^2\) are divisible by \(R\). Moreover \(P_v(w')-P_v(w)=-2(v-u)(w'-w)\) has valuation \(J-3\), since \(w'-w\) is odd. Their normalized units therefore differ by 2 mod 4, yielding distinct conductor-16 phases. Both candidates are separated using only the predetermined queries. At \(Q=16\) one coefficient can take at most ten distinct scalar complex values, so the affine two-query construction is optimal there too.

The claim is a worst-case limitation for exact linear-in-\(S\) Fourier readings, not an information bound for arbitrary observations of the latent input variables.
