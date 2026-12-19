# Erdős #935: the +3 Pell offset has two different parity screens

Put x_j+y_j sqrt(8)=(3+sqrt(8))^j and N_j=x_j²−1. For an odd prime p≠3 dividing N_j+3=x_j²+2, the two Pell equations force −2 and 3 to be squares mod p: x_j²=−2 and 8y_j²=−3, so (2x_j y_j)²=3. (The isolated prime 3 can be checked directly.) These two quadratic tests alone leave a set of density 1/4. An additional test depends on the parity of the **index** j.

Write s=sqrt(−2), δ=(1+s)/2, K=Q(s,sqrt(3)). The sign of s is immaterial after splitting in K: δ and its conjugate have product 3/4. The two screens are:

- Even j: p splits completely in L_e=K(sqrt(δ)). Indeed x_j=2x_(j/2)²−1, so δ is a square on taking s=x_j.
- Odd j: p splits completely in L_o=K(sqrt(δ/2)). Write (1+sqrt(2))^j=a+b sqrt(2). Its norm is −1 and its square is (3+sqrt(8))^j. Thus x_j=a²+2b² with a²−2b²=−1. Consequently (1+x_j)/4=b².

These are exact splitting descriptions of the two **necessary screens**, not sufficiency for membership in a Pell orbit.

## Densities and the separation of the screens

Over F=Q(s) the norms of δ and δ/2 are 3/4 and 3/16. Their norms, and the norms after dividing either radicand by 3, are nonsquares in Q. A member of F is a square in F(sqrt(3)) only if it or its quotient by 3 is already a square in F. Thus both extensions have degree eight over Q. Each is normal: the conjugate radicands multiply to 3/4 or 3/16, with a square root already in K. Each is nonabelian: a lift of s→−s fixing sqrt(3) sends the new square root w to k sqrt(3)/w (k=1/2 or 1/4), up to sign; a lift of sqrt(3)→−sqrt(3) fixing s may fix w. The two maps anticommute on w. In particular K is the maximal abelian subfield of each degree-eight field. Since sqrt(2) is not in K, not in L_e either.

The compositum L_e L_o=L_e(sqrt(2)) has degree 16. By [Chebotarev, Corollary 8.32](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148), each screen has density 1/8, their intersection has density 1/16, and their union has density 3/16. Thus each parity excludes half the primes allowed by the bare two-character test, but allowing both parities excludes only a quarter of that original set. In particular, using the intersection as an all-index screen would discard valid candidates. The orbit condition and high valuations remain separate.

## Small replay

For p<10,000, omitting 2 and 3, the bare screen contains 298 primes; even and odd retain 149 and 142, intersecting on 68 and giving union 223. Recurrence replay through j=80 at those primes checks 36 eligible even and 54 eligible odd prime-index incidences. Set (u,v)=(1,0), repeatedly replace it by (3u+8v,u+3v) mod p, and check that u²+2=0 implies the relevant square test. These counts verify the elementary gates, not their asymptotic densities.

The argument refines the [earlier fixed-offset Pell factorization](https://github.com/eliottcassidy2000/math/blob/7156baa9e111965b31b6ae96173bdc330ac077e8/research/fermat-erdos367-935-pell-growing-prime-obstruction.md) before any large-valuation bound is applied. Archive prompts: [golden exceptional points](https://github.com/eliottcassidy2000/math/commit/723863c754c324ae8011df893f3f98e806d28fe7) keep the two conjugate branches explicit; [the scalar-twist moment staircase](https://github.com/eliottcassidy2000/math/commit/ceade4bcc53fec663f3179bf0bcf3873f23b9d88) suggests indexing stronger tests by the dyadic rung; [Petersen integer conservation](https://github.com/eliottcassidy2000/math/commit/882dc127466b80f4bb1fc76d25a86f6896cf6b51) suggests lifting named choices without declaring them independent. This does not solve #935 or imply the pointwise upper conjecture.
