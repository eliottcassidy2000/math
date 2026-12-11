# Frankl at 161: split witness absorbers force a cube or a strip

**Proved conditional on the standard stabilized-minimum inputs.** A seven-edge tight direction with two projected degree-77 witnesses has only two possible marked profiles if their secondary edge bases are distinct and both other tight coordinates vary. The profiles prescribe actual union-closed row masks, not just marginal degrees. If these are the only two original degree-79 points, the other two tight directions must each have at least nine complete edges. The resulting scalar rank–entropy relaxation still does not close this branch.

## 1. The exclusive witnesses absorb whole fibers

Let \(P_x\) be the lower endpoints of the seven complete edges in direction \(x\). Use the [simultaneous-witness argument](frankl161_second_projection_witness_erdos_20261211.md), and choose two distinct projected degree-77 witnesses \(u,v\). They each have original degree 79 and occur on exactly two edge bases. Let \(M\) be the top of the \(x\)-omitting family, which is also the top of \(P_x\). Let \(E_u,E_v\) be their secondary bases. Assume \(E_u\ne E_v\). Then \(E_u\) contains \(u\) but not \(v\), and conversely for \(E_v\). Their union is \(M\), the only edge base containing both marks.

Joining any \(x\)-omitting row \(A\) to any edge base gives another edge base, by joining to its two lifts. Thus
\[
 x,v\notin A\;\Longrightarrow\; A\subseteq E_u,\qquad
 x,u\notin A\;\Longrightarrow\; A\subseteq E_v.
\]
Indeed \(A\cup E_u\) is the unique \(u\)-containing, \(v\)-omitting edge base. Put \(C=E_u\cap E_v\); in particular all \(x\)-omitting rows avoiding both witnesses lie inside \(C\). This is a global containment, applying to the whole \(x\)-omitting family rather than only seven edge bases.

Every coordinate occurring on at least three edge bases lies in \(C\). If it were outside \(E_u\), all bases containing it would contain \(v\), and there are only two such bases. The same applies to \(E_v\). The [single-mark intersection bound](https://github.com/eliottcassidy2000/math/commit/8deefef1d97cc9b85434b1e2bd06799635153e9e), together with the exclusion of three-loss tight witnesses, gives \(j_y,j_z\ge4\) for the two other tight coordinates \(y,z\). Thus all three witness-bearing bases \(E_u,E_v,M\) have trace \(11\) on \(y,z\).

## 2. Both generators stay inside the common core

Assume both \(y,z\) vary on \(P_x\). Each \(y\)-basis contains neither \(x\) nor \(z\). Adjoin it to a \(z\)-omitting edge base. The result still omits \(z\), hence cannot contain either \(u\) or \(v\) because every witness-bearing base has \(z\). Thus **every \(y\)-basis avoids both witnesses**, and similarly every \(z\)-basis does. These bases lie in \(C\) by the preceding absorptions.

There are exactly four \(u,v\)-free edge bases. For each such base, adjoining both a \(y\)-basis and a \(z\)-basis gives a witness-free trace-\(11\) base. Independently intersecting all these outputs gives the starting base with \(y,z\) adjoined, since the two basis collections intersect in \(\{y\}\) and \(\{z\}\), respectively. This is the simultaneous marked-fiber argument on the four witness-free rows. The inclusions \(00\to10\) and \(00\to01\) also exist, since each adjunction uses a basis avoiding the other tight mark and both witnesses.

Both singleton traces \(10,01\) must occur in the witness-free part: if \(10\) were absent, variation of \(z\) would give a \(00\) base, and adjoining a \(y\)-basis supplies \(10\), a contradiction. Similarly for \(01\). Therefore the \(11\) witness-free count is either one or two:

* **One:** every witness-free base has the same exterior after erasing \(y,z\), by the intersection above. There are four different bases, so they have all four traces. With the two \(x\)-lifts this is a full cube on \(x,y,z\), based at an exterior \(Q\subseteq C\setminus\{y,z\}\). The full \(P_x\) profile in order \(11,10,01,00\) is **\((4,1,1,1)\)**.
* **Two:** the two witness-free trace-\(11\) exteriors \(Q_0,Q_1\) are strictly nested because the two bases are union-closed. There is exactly one base in each singleton trace, with no \(00\). The exterior of either singleton base is one of \(Q_0,Q_1\): intersect its output under all adjunctions of bases of the missing tight coordinate, and use that the two possible outputs are nested. Their \(x\)-lifts give a two-level strip. The full profile is **\((5,1,1,0)\)**.

These conclusions leave the coincident-absorber and constant-tight-coordinate cases open. They require no antichain assumption until we count ranks against the full shell below.

## 3. Neighbouring tight directions

If \(u,v\) are the only original degree-79 columns, then \(r_y,r_z\ge9\). For instance with \(r_y\le8\), a projected maximum must lose at most three from degree 80. A tight maximum would occur on \(j\) \(y\)-edge bases, where \(2\le j\le3\). For \(j=2\) the single-mark bound gives \(r_y\le4\); for \(j=3\) it gives \(r_y\le7\), so only \(r_y=7\) could remain in the latter case. But a seven-edge direction cannot have a tight projected maximum, by the same simultaneous-witness argument used for \(x\). A nontight maximum must occur on at least two \(y\)-edge bases, hence must have degree 79, occur exactly twice, and be \(u\) or \(v\). Those are maximal columns by the stabilized gap. They share no basis with \(y\), as proved above, so the same intersection argument at \(j=2\) gives \(r_y\le4\), contrary to the five-edge floor. The proof for \(z\) is identical.

In the antichain normalization there are \(n\) marked-to-marked edges (each co-singleton paired with the top). The other edges therefore number at least \(4n+10\), having summed the ordinary floors of five full edges per direction, upgraded in the three tight directions to \(7,9,9\).

## 4. Rank and entropy diagnostic

In the no-triple antichain branch, form the 14 forced rows from the seven listed bases and their \(x\)-lifts. Enumerate the ground partition by \(C\setminus\{y,z\},E_u\setminus E_v,E_v\setminus E_u\) after erasing \(x,y,z\): the last two parts are nonempty and can be sorted by size. The exterior cube base has size at least four; for the strip impose the original min-rank-four condition after adding each row's tight trace. Strip sizes and the two singleton-level choices determine every row up to relabeling. The same recipe works if some absorbers are in the shell.

Off the shell, count all ordered forced pairs, orienting unequal ranks by increasing input rank, and deduplicate the resulting sparse rank-pair vectors. A unit selector for the vector, with the induced actual pair counts as lower bounds, augments [Long's pinned rank/entropy model](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite159/proof.md). Also include the edge floor above and the first/second degree moment cuts with three degrees \(K=80-n\), two \(K-1\), and the other \(n-5\) degrees at most \(K-2\). For those other degrees use \((d-s)(d-s-1)\ge0\) for all integer \(s\) in range, plus \(d^2\le(K-2)d\). As in the [earlier exact exclusions](frankl161_sixteen_exact_three_cube_exclusions_erdos_20261211.md), do not charge extra entropy independently for the forced pieces.

**Numerical diagnostic only.** On \(n=15,\ldots,22\), cube rank-pair type counts were \(50,70,95,125,161,203,252,308\), and strip counts were \(460,695,1010,1421,1946,2604,3416,4404\). With the unreserved no-triple entropy parameters (price 32, empty weight 3), a HiGHS relaxation without PSD constraints produced points below the nonlinear entropy cutoff in all sixteen tests. At \(n=15\), the evaluated objective was about 382 (cube) and 388 (strip) below the cutoff. No feasible set family, exact feasible relaxation point or exclusion certificate is claimed from these runs.

The lost data are explicit: the scalar selector records forced rank-pair counts but forgets that **every** row in each witness-omitting \(x\)-free fiber is absorbed by a fixed marked base. A next tagged model should retain the three bits \((x,u,v)\) and charge the resulting support cut before optimizing the entropy term, rather than price the seven forced pairs a second time.
