# Exact dyadic fibers of the fixed length-32 Collatz pair

The [sharp pair](https://github.com/eliottcassidy2000/math/blob/5593eaf8d5f76246eb78f2c93e02a8ba526f970a/research/collatz-shared-square-joins-sharp-31-32-pell-witness.md) has examples at every rung k≥7. The stronger, useful-for-sieving statement is that there are **exactly four full Pell-exponent classes per rung**, all of one explicitly determined modulus. On the dyadic axis alone there are just two classes, and their sum is independent of the rung modulo the available precision.

Use U=5+2√6, S=1+√6, u_e+v_e√6=SU^e, P=14755320499, J=3^20, K=92064214136, and B(e)=(8Jv_e²+K)/P. If e−f has valuation t≥1, the known unit squaring identity gives v₂(v_e−v_f)=t+1. As both v coordinates are odd and congruent modulo 4, v₂(v_e+v_f)=1. Consequently
```
v₂(B(e)−B(f)) = t+5.
```
Both B(0) and B(1) vanish mod 64. By lifting one bit at a time, each parity of e maps bijectively, after completion, onto 64Z₂. At k the target is B≡2^(3k) mod 2^(3k+3). It therefore determines precisely one even and one odd exponent class modulo 2^(3k−2), not 2^(3k−1). For k=7 they are 523672 and 416789 mod 524288. At k=8 they are 2162072 and 1924117 mod 4194304.

There is a single dyadic reflection between these two branches. Let c be the unique odd exponent in Z₂ with B(c)=B(0). Then v_c=−1 because odd exponents have v≡3 mod 4. The norm gives u_c=±1, and u_e≡1 mod 4 on both branches, so u_c=1. Thus U^c=conj(S)/S=(-7+2√6)/5 and B(c−e)=B(e). One branch determines the other at every requested depth. For example c≡416173 mod 524288.

Integrality is the four exponent classes mod P−1 from the [common-Pell-clock calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md), two of each parity. Since v₂(P−1)=1, CRT gives exactly four classes modulo (P−1)2^(3k−3); the congruence mod 3^20 is automatic from the formula for B. In those classes the original two orbit joins are genuine for all sufficiently large |e| by the pinned affine witness. Thus their natural density in the integer exponent clock *at rung k* is 4/((P−1)2^(3k−3)). This is density in the exponent clock, not in natural-number seeds, and does not assert a third join.

In a reverse-tape test the terminal dyadic predicate can leave a finite set of rungs and one stabilized tail. Keep its permitted rungs rather than just an existential yes: each permitted rung k contributes these two exact dyadic classes. A surviving tail k≥K is safely screened by the relaxed predicate B≡0 mod 2^(3K), which gives one dyadic class of each parity mod 2^(3K−5). Intersect with the marked ternary and prime clocks before reading new square conditions; this never swaps the seed between knots. 
