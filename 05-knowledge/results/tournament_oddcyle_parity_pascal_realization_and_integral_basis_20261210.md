# Every odd-cycle parity vector is realized on the smallest possible tournament

The [unimodular odd-partition clock](tournament_odd_partition_unimodular_two_adic_clock_20261210.md) reads single odd-cycle parities. They really are independent on actual tournaments, not just formal coefficients. All \(2^m\) parity vectors for lengths \(3,5,\ldots,2m+1\) already occur on \(2m+1\) vertices, all with one transitive spine and one apex. There is also a full integral basis of Rédei–Berge data built from actual ordered joins.

## Antipalindromic apex: exact binary Pascal law

Take the \(2m\)-vertex transitive spine \(v_0\to v_1\to\cdots\to v_{2m-1}\) (every smaller index beats every larger index). Add \(w\), writing \(a_i=1\) if \(w\to v_i\). Impose
\[
 a_{2m-1-i}=1-a_i,\qquad 0\le i<m.
\]
For \(k\ge3\), a directed \(k\)-cycle necessarily goes through \(w\). Given its first and last spine vertices \(i<j\), all the other vertices must occur in increasing order, so its count is
\[
 c_k=\sum_{i<j}a_i(1-a_j){j-i-1\choose k-3}.
\]
Reflect the pair \((i,j)\mapsto(2m-1-j,2m-1-i)\). Its flag product is unchanged by the antipalindrome, and its gap is unchanged. Every two-element orbit cancels modulo 2. The fixed pairs have \(j=2m-1-i\) and contribute \(a_i\). For \(0\le \ell<m\), this gives
\[
 \boxed{c_{2\ell+3}\equiv
 \sum_{i=0}^{m-1} a_i {m-1-i\choose \ell}\pmod2 .}
\]
The binomial reduction uses \((1+x)^{2h}\equiv(1+x^2)^h\). Reverse the \(a_i\)'s and this is the Pascal upper triangle with diagonal ones. Invert from \(c_{2m+1}\) downward to construct the unique tournament **in this flag family** for any desired parity vector. For example \(c_7=a_0,\ c_5=a_1,\ c_3=a_0+a_1+a_2\) modulo 2 when \(m=3\).

It is impossible on fewer vertices to realize a vector with \(c_{2m+1}\) odd. A further universal source makes the same statement at even order without changing any cycle count. Thus even a nonlinear report recovering all these single-cycle parities must distinguish \(2^m\) outputs at order \(2m+1\). No disjoint nontrivial cycle pairs occur in this family, since all cycles use the same apex. The first binary shell is therefore independently tunable without interacting with the packing shell.

## Integral spanning basis for all packing channels

For odd \(j\ge3\), let \(R_j\) be the transitive tournament of order \(j\) with just its edge from first to last reversed. A directed cycle in \(R_j\) contains that edge and a chain between its endpoints; any chosen chain vertices are forced into increasing order. Two cycles cannot be disjoint. Setting \(z_j=2p_j\), the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569) gives
\[
 U_{R_j}=p_1^j+\sum_{\substack{3\le k\le j\\k\ {\rm odd}}}
            {j-2\choose k-2}\,z_k p_1^{j-k}.
\]
The coefficient at \(z_j\) is one. It follows recursively that the generator change \(z_j\leftrightarrow U_{R_j}\) in the graded polynomial algebra \(\mathbb Z[p_1,z_3,z_5,\ldots]\) is integral and triangular in both directions. Also \(U_{\{v\}}=p_1\). For any odd partition of \(n\), take the ordered join of those \(R_j\)'s and singleton components. No cycles cross a join, so these actual tournaments give exactly the products of the new generators. Thus their \(U_Q\)'s form a **unimodular basis** of the entire degree-\(n\) scaled packing lattice, simultaneously over the integers and after every modular reduction. The unscaled \(p_j\) coefficients of course still carry the factor \(2\) per nontrivial cycle.

This is a sharp lower bound on the number of scalar field-valued linear coordinates needed to read the whole lattice after scaling, even if testing only actual tournaments and requiring a linear decoder: a decoder correct on these tournaments must be correct on their span. It does not assert that arbitrary whole packing vectors occur on a single tournament. The apex construction above is a separate realizability result for the first binary shell, where no linear-decoder qualification is necessary.
