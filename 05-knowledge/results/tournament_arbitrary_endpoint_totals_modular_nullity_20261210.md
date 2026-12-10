# Strong tournaments program every endpoint total and arbitrarily large modular nullity

December 10, 2026. Combine [the corrected chain insertion block](tournament_chain_insertion_outgoing_saturation_correction_20261210.md) with the one-apex transitive-spine calculation. This is a modular construction, not a claim of rational singularity or a construction of every total Hamiltonian count.

**Every integer \(M\ge1\) is the number of Hamiltonian paths ending at a specified vertex of a strong tournament on at most \(\lfloor\log_2 M\rfloor+4\) vertices.** Consequently, for any \(M\ge2\) and \(L\ge1\) there is a strong tournament of order at most \(\lfloor\log_2 M\rfloor+4+L\) with at least \(L\) independent coordinate vectors killed by its endpoint matrix modulo \(M\) (after indexing the designated endpoints). In particular for every prime \(p\) one can force arbitrary nullity mod \(p\), using only logarithmically many vertices beyond the desired nullity. Over the integers, the construction splits off a direct summand \((\mathbb Z/M)^{L-1}\) from the cokernel.

## The program for one exact endpoint

Start with a transitive spine \(1\to2\to\cdots\to k\) and an apex \(a\); require \(a\to1\) and \(k\to a\), so the displayed cycle through the spine makes the tournament strong. Write \(b_r=1\) when \(a\to r\) and zero otherwise. Choose a marked spine vertex \(j\) with \(2\le j\le k-1\). The number \(A_j\) of Hamiltonian paths ending there is
\[
A_j=2^{j-2}+b_j+\sum_{r=2}^{j-1}2^{j-r-1}b_r.
\]

For detail, a path not beginning or ending at the apex splits the spine into two increasing runs surrounding the apex. The apex-start path has to end at \(k\), so contributes nothing to \(A_j\). A spine start \(i>1\) forces 1 to be at the beginning of the second run and \(k\) to be at the end of the first. If \(2\le i<j\), each intermediate spine vertex in \((i,j)\) chooses a run freely, giving \(2^{j-i-1}\) paths. If \(i=j+1\) there is just one; if \(i=j\) or \(i>j+1\) there are none. Their sum is \(2^{j-2}\), including \(j=2\). For start 1 the first vertex \(r\) of the second run must satisfy \(2\le r\le j\) and \(b_r=1\); the first run ends at \(k\). There is one assignment if \(r=j\), and \(2^{j-r-1}\) otherwise. This is exactly the remaining expression.

The coefficients for the flags \(b_2,\dots,b_{j-1}\) are the powers \(2^{j-3},\dots,1\), so by themselves they supply every integer \(0,\dots,2^{j-2}-1\). The extra flag \(b_j\) extends this to \(2^{j-2}\) inclusive. Thus the possible totals are **every integer in \([2^{j-2},2^{j-1}]\)**. For the claimed size bound choose \(j=2+\lfloor\log_2 M\rfloor\) and \(k=j+1\); the relevant flags encode the binary expansion of \(M-2^{j-2}\). This gives exact marked endpoint totals, not just congruences.

## Amplification by a chain

Mark this vertex \(v=j\) and insert \(L\) vertices \(P_1\to\cdots\to P_L\), all dominated by \(v\) and all dominating every other old vertex. Strongness persists by inserting that chain on the old spanning cycle just after \(j\). For the endpoint matrix of the enlarged tournament, columns ending at \(v,P_1,\dots,P_{L-1}\) have zero entries in all old-start rows, and all their entries in new-start rows are multiples of \(A_j=M\). Indeed the two-run partition argument in the corrected insertion proof factors each bottom entry into an old path ending at \(v\) times its chain assignment count. Thus all \(L\) columns vanish modulo \(M\).

For the integral statement, the corrected block form is \([\widehat H,0;e_1b^\top,MI_L]\) up to unimodular row and column operations. Here \(\widehat H\) is the outgoing-saturated seed; no equality with the original endpoint matrix is needed. Only the first new row couples to the old columns. The other \(L-1\) copies of the scalar block \([M]\) therefore split off integrally. Equivalently the integer cokernel contains the indicated direct summand regardless of what happens in the saturated block. The construction shows why good real behavior cannot be inferred merely by expecting some fixed prime to witness modular full rank in strong tournaments.
