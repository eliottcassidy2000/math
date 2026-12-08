# Shared prime gluing for abc triangles and classification of prime-AP tournaments

Builds on the [one-variable Chen move](https://github.com/eliottcassidy2000/math/commit/f3a2fbf347a33a25bdf994681112fd4f674e268e). No abc height bound or Chan–Pak assertion is implied.

## Shared-center weak approximation

Start with primitive positive triples \(a_i+b_i=c_i\) for \(1\le i\le k\). There are arbitrarily large common fresh primes \(q\) and distinct fresh primes \(P_i,R_i\) with \(a_iP_i+b_iR_i=c_iq\), carrying independently prescribed real targets \(a_iP_i/(c_iq)\) in any open subinterval of \((0,1)\). The old valuations on all three branches stay intact. The construction uses the linear forms \(q,\ q+b_i u_i,\ q-a_i u_i\). They have pairwise nonproportional linear parts. The real ratios are \(a_i(1+b_i u_i/q)/c_i\); positivity gives the full open interval. Work in a positive-volume convex region in the scaled variables, away from coincidences, with prime values comparable to the common scale. Force \(q\equiv1,u_i\equiv0\) at the finite protected set in the simplest case; any other prime admits the same local unit test. Apply [Green–Tao](https://annals.math.princeton.edu/2010/171-3/p08) with [Green–Tao–Ziegler](https://annals.math.princeton.edu/2012/176-2/p11).

At protected primes this also approximates any local fractional target in the same valuation stratum: set \(q=1\) locally and \(P_i=\xi_i/(a_i/c_i)\), \(R_i=(1-\xi_i)/(b_i/c_i)\), both units. To solve \(P_i=1+b_i u_i,\ R_i=1-a_i u_i\) integrally, use whichever of \(a_i,b_i\) is a unit; the other equality follows. Work modulo sufficiently high powers before invoking CRT. For a common interior unbounded-scale move, every numerator/denominator leg of a triangle must grow; with old valuations fixed this costs at least three distinct fresh primes per triangle. Sharing the denominator uses \(2k+1\) primes for this specified star-composition.

All sites can be 3 mod 4, subject to compatibility with other prescribed local conditions. For three such sites \(P,R,q\), set cyclic arrow signs \(x=(R/P),y=(q/R),z=(P/q)\). Then
\[
xz=-(bc/P),\quad xy=-(ac/R),\quad yz=(ab/q).
\]
Read the additive relation at one site at a time and use quadratic reciprocity. This fixes the three arrows up to simultaneous reversal. For \(a=b=1,c=2\), with \(q=3\bmod8\), choosing \(u_i=0\bmod8\) makes a cycle, while choosing \(u_i=4\bmod8\) makes a transitive triangle with q in the middle. Each of the \(2^k\) type assignments occurs with the same positive asymptotic density in any common fixed allowed real box, conditional on \(q=3\bmod8\) and every \(u_i=0\bmod4\). The mod 8 cells have the same covolume, all their forms are odd, and at each odd prime the change of affine parametrization is bijective. This does not claim independence of signs on unmarked inter-arm edges.

At a fixed reference prime \(\ell\ge7\), \(\ell=3\bmod4\), away from coefficients, arbitrary arrows from the reference to the new sites are possible if they do not conflict with other imposed congruences. Choose a unit q with its required character; put \(t=aP/(cq)\). The prescribed characters \(A,B\) on \(t,1-t\) have \((\ell-2-A-B-AB\chi(-1))/4>0\) solutions by the quadratic Jacobi sum. One can choose each u independently to land in its class. In the compact interior construction the three new primes are each comparable to q, so ABC quality tends to \(1/3\), not to 1.

## Exact classification on one prime arithmetic progression

Let \(p_i=a+id\), \(0\le i<n\), be distinct increasing primes \(>n\), all 3 mod 4. Draw \(p_i\to p_j\) when \((p_j/p_i)=1\). For n at least four the possible ordered arrow patterns **up to global converse** are exactly
\[
2^{\pi(n-1)+1}.
\]
All occur infinitely often.

Proof. For \(i<j\) the arrow sign is \(((j-i)/p_i)(d/p_i)\). For adjacent i,j, reciprocity gives \((d/p_i)=(d/p_j)\). The common bit can therefore be removed by taking the converse if necessary, so every adjacent edge points forward. What remains is exactly
\[
 (-1)^{v_2(j-i)(b+(i\bmod2)\eta)}
 \prod_{\substack{\ell\ {\rm odd\ prime}\\\ell\mid j-i}}
 s_\ell^{\,v_\ell(j-i)},
\]
with \(b\in\{0,1\}\) from \((2/p_0)=(-1)^b\), \(\eta=d/4\bmod2\), and \(s_\ell=(\ell/p_0)\). For an odd prime \(\ell\le n-1\), if \(d\) were nonzero mod \(\ell\), the first \(\ell\) terms would visit zero, contradicting that every prime is \(>n\); hence all \(p_i\) are equal mod \(\ell\). Reciprocity and their common mod-4 class give the same \((\ell/p_i)\). The dyadic character is constant when \(d\equiv0\bmod8\), and alternates otherwise. Conversely prescribe \(a\bmod8\) and \(d\bmod8\), force \(d=0\) mod every odd prime \(\le n\), and pick \(a\bmod\ell\) using reciprocity to prescribe each \(s_\ell\); the finitely many local tests are admissible, and at other primes take \(a=1,d=0\). Apply the same linear-forms theorem to \(a+id\) in a box with \(a,d>0\). The choices can be read off from the two gap-2 edges starting at 0 and 1, and from one gap-\(\ell\) edge for each odd prime \(\ell<n\). Thus the count is exact in the indicated ordered, converse-normalized sense; it is not an unlabeled class count.

The arithmetic is dyadic and prime-factorized at once: gap squares erase the prime signs; parity of the starting row matters only for gaps with odd dyadic valuation. Several progressions sharing a starting prime necessarily share the odd gap signs and the first dyadic bit; their step bits \(\eta\) can be selected independently by using separate d variables and the same CRT argument. A whole pattern is therefore not a collection of independent local triangle choices.

## Connection to Hamiltonian totals

The ordinary subset recurrence \(F(S,j)=\sum_{i\in S-\{j\},\,i\to j}F(S-\{j\},i)\) on the normalized signs gives exact finite signatures. The 4-vertex totals are 1,3,5, and 5-vertex totals are 1,3,9,11,13,15. The 4-board is enough for source- and sink-cycle types on actual prime addresses; those types are converse. Examples relevant to the repository include:
- 127 on 7 primes from \(5651+840i\);
- 137 on 7 primes from \(2659+420i\);
- 293 on 8 primes from \(3167+6720i\);
- 641 on 8 primes from \(6043+840i\);
- 1873 on 9 primes from \(21031+9240i\);
- 2447 on infinitely many 9-prime progressions by the classification with \(b=1,\eta=1,s_3=-1,s_5=s_7=1\).

When \(b=\eta=1\) and all odd signs are positive, backward edges are confined to even indices and odd dyadic valuations. All indices through the last even index form a strong component when there are at least three vertices (overlapping directed triangles at \(2i,2i+1,2i+2\)); a trailing odd index is only a sink. Consequently the path sequence starts \(1,1,3,3,9,9,65,65,665,665,10303,10303,\dots\). The 63 near-miss is literally 65 here. The separate issue of finding both a target prime and its sevenfold value from a uniformly controlled family of such patterns is not settled.
