# Growing the symmetric Fermat board by independently sized exterior chains

**PROVED by a finite periodic certificate.** In the 14-vertex tournament with a seven-carousel module and exactly \(7\cdot65537\) Hamiltonian paths, replace any one or any two of the seven outside sites by transitive chains. Their lengths may be any positive integers, chosen independently. The resulting tournament has \(7(2^k+1)\) Hamiltonian paths for an integer \(k\ge0\) **if and only if both lengths are one and \(k=16\)**. Every expanded board retains the original sevenfold symmetry. This rules out these entire one- and two-parameter extensions, while leaving changes involving more slots or other tournaments open.

The same construction supplies explicit *other* prime septuples. At two exterior sites the normalized height as a function of chain size \(n\) is respectively
\[
      60250\,2^n-54963,\qquad 27020\,2^n+11497 .
\]
The first realizes prime quotients 186,037 and 909,037 at \(n=2,4\); the second realizes 876,137 and 55,348,457 at \(n=5,11\). These are genuine symmetric tournaments with seven times those numbers of ordinary paths. Both sequences are exponential families of integers; infinitely many prime values are not asserted.

## The rooted polynomial from the actual graph

Use quotient vertex labels \(0,\ldots,7\) and outmasks \((190,220,248,240,96,194,129,16)\). Replace site 2 by the seven-carousel, with winning differences 1, 2, 3 in \(\mathbf F_7\). The Hamiltonian count is 458,759. When paths are cut into their maximal carousel runs, the seven normalized ordered path-cover counts at that site are
\[
 A_i/7=(25,234,954,2160,2880,2160,720).
\]
The two seven-site modules and their common substitution formula are proved in the [tournament packet](TOURNAMENTS.md). The graph here uses the carousel.

Fix two distinct outside slots \(y,z\) and give them respective chain lengths \(a,b\). Divide the Hamiltonian count by seven and write the result \(U_{yz}(a,b)\). For \(i,j,k\ge1\), let \(W_{ijk}\) count words in the quotient in which the carousel, \(y,z\) occur respectively \(i,j,k\) times, the other five vertices once, and every consecutive pair is an arc. Consecutive equal letters are forbidden. Put \(C_{jk}=\sum_{i=1}^7(A_i/7)W_{ijk}\). Sending each chain element to the ordinal number of its run is an onto map to the set of runs; within a nonempty run its path is forced. Consequently
\[
 U_{yz}(a,b)=\sum_{j,k} C_{jk}\,j!{a\brace j}\,k!{b\brace k}
             =\sum_{s,t} d_{st}s^a t^b .
\]
Here \({a\brace j}\) is a Stirling number of the second kind. Inclusion–exclusion over the unused run labels gives
\[
 d_{st}=\sum_{j\ge s,k\ge t} C_{jk}(-1)^{j+k-s-t}
                     {j\choose s}{k\choose t}.
\]
All sums are finite independently of \(a,b\). For example, if \(y\to z\), all occurrences of \(y\) except possibly an initial one require a preceding letter which beats \(y\), and this cannot be \(z\). So \(j\) is bounded by one plus the total available number of such other letters, giving at most seven copies of the carousel and one of each singleton. If \(z\to y\), use following letters beaten by \(y\) instead. The analogous bound holds for \(k\).

For one port the resulting coefficients can all be displayed. Each row lists \((d_1,d_2,d_3,d_4)\) such that \(U(n)=\sum d_i i^n\).

| Slot | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|
| 0 | −54,963 | 60,250 | 0 | 0 |
| 1 | −6,441 | −36,794 | 48,522 | 0 |
| 3 | −25 | 6,816 | 17,310 | 0 |
| 4 | −4,569 | −16,796 | 34,566 | 0 |
| 5 | 4,781 | −38,454 | 8,888 | 27,750 |
| 6 | −46,013 | 2,522 | 35,502 | 0 |
| 7 | 11,497 | 27,020 | 0 | 0 |

## From two congruences to all lengths

Choosing one representative in each chain leaves the original induced tournament. Hamiltonian counts cannot decrease upon adjoining a vertex: any directed Hamiltonian path admits insertion at its start, its end, or a compatible transition, and deletion recovers the input. Thus \(U\ge65537\), and a solution \(U=2^k+1\) has \(k\ge16\). It must satisfy both
\[
 U=1\pmod{1024},\qquad
 U\bmod65535\in\{1+2^e\bmod65535:0\le e<16\}.
\]
The second modulus is \(3\cdot5\cdot17\cdot257\). At any of these four primes a nonzero base power has period dividing 256, and a zero base power vanishes at every positive length. At modulus 1024, every odd base has period dividing 256; every even base vanishes from length 10 onward. In each length coordinate independently, keep 1 through 9 as absolute values and represent every later value by the unique congruent integer in \([10,265]\) modulo 256.

**FINITE-EXACT.** For all 21 unordered pairs of ports and every one of the \(265^2\) length pairs, the only survivors are the original \((1,1)\) at each port pair and one additional entry: \((y,z)=(3,6)\), \((a,b)=(229,122)\). At this last entry the residue modulo 65535 is 513. To decide its full infinite residue class, work modulo 2048. The two lengths reduce to 229 or 485 and 122 or 378 respectively, since unit powers have period dividing 512 and the lengths are past the vanishing threshold for nonunits. All four combinations have \(U=1025\pmod{2048}\), incompatible with \(k\ge16\). This proves the iff statement. The residue representative 1 corresponds only to the actual length one.

**Further obstruction for arbitrary fixed decorations at the two binary ports.** Let \(H(M)\) be the Hamiltonian count of a nonempty tournament, and \(E_2(M)=\sum_{S\subseteq M}H(M[S])H(M\setminus S)\), with empty count one. Both functions multiply under ordinal sums. The second does so by independently choosing and ordering each colored subsequence in every summand. Its nonempty-two-path part is \(A_2(M)=E_2(M)-2H(M)\). The one-port cover coefficients at slots 0 and 7 vanish beyond two runs, so substituting an arbitrary \(M\) there gives
\[
 U=(65537-2c)H(M)+cE_2(M),\quad c=60250\text{ or }27020.
\]
This follows also by uniqueness of the expansion in distinct exponential bases after the Stirling transform. For a fixed \(M\) with a transitive chain of \(n\) vertices adjoined before or after it, only the second term is multiplied by \(2^n\). The constant \((65537-2c)H(M)\) cannot equal one in either case. Any subsequent hit of a height \(2^k+1\) must therefore satisfy
\[
 \min(k,n+v_2(cE_2(M)))\le v_2\big((65537-2c)H(M)-1\big).
\]
Only finitely many \(n\) can work at a fixed decoration. This bounds a different class of modifications from the two-independent-chain theorem.

**Replay.** Run `python3 -B families_check.py` here. It constructs the 14-vertex tournament, checks its ordinary count by subset DP, obtains every two-variable polynomial by a separate recursion on quotient words, and exhausts all indicated periodic representatives with integer arithmetic. Trial division checks the four new prime-quotient examples.
