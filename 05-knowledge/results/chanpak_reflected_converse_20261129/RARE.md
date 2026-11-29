# When most paired black lines join two converse pairs

**PROVED.** Draw an edge uniformly from the reflection-paired black multigraph of order \(n\), with each loop counted once and parallel copies retained. The probability \(p_n\) that it has even one mixed self-converse endpoint satisfies
\[
       \log_2 p_n=-\frac{n^2}{4}+\frac n2\log_2 n+O(n).
\]
In particular both endpoints are merged pairs of different converse classes with probability tending to one. At \(n=5\) none of the twelve black edge orbits has this type. The estimate counts lines with multiplicity. Choosing isomorphism classes uniformly gives a different probability.

Fix the Hamiltonian path \(0\to1\to\cdots\to n-1\). Write \(E=\binom n2,\ d=E-(n-1),\ m=\lfloor n/2\rfloor\). There are \(2^d\) tilings. Write \(S\) for the number lying over self-converse tournaments and \(B\) for the blue tilings (fixed by positional reflection). All blue tilings are in \(S\); the other \(S-B\) are black flags at mixed vertices. There are four tilings per black edge orbit, and either two or four of these flags are at mixed endpoints whenever there is such an endpoint. Consequently
\[
 \frac{S-B}{2^d-B}\le p_n\le\frac{2(S-B)}{2^d-B}.
\]
The count \(B=2^{\lfloor(n-1)^2/4\rfloor}\) follows by pairing nonspine arcs under positional reflection. [Black quotient, flags and loops](../merged_metagraph_black_quotient_bridges_20261020/README.md)

A self-converse tournament has an anti-involution. Indeed its automorphism group has odd order (a nonidentity involution would exchange the ends of some arc). Taking the group of automorphisms and anti-automorphisms, Cauchy's theorem supplies an involution in the other coset. An anti-involution pairs all sites except possibly one, since two fixed sites would reverse their mutual arc. There are \(n!/(2^m m!)\) candidate involutions, with \(m\) invariant unordered pairs. The reversal of the endpoints compensates for the converse on each such pair. The other unordered pairs occur in two-element orbits. Thus before imposing the path an involution admits \(2^{(E+m)/2}\) orientations. This gives an upper bound on \(S\) after summing over the candidates.

For a lower bound, split the ordered path into two consecutive \(m\)-site intervals \(A,B'\), with a fixed central site between them at odd order. Number each interval increasingly from zero. Choose any bijection \(f\) between their indices satisfying
\[
                       f(i)\equiv m-1-i\pmod3 .
\]
Pair \(A_i\) with \(B'_{f(i)}\). These are at least \(m!/3^m\) choices: the exact number is the product of the factorials of the three residue-class sizes, and the corresponding multinomial coefficient is at most \(3^m\). Every choice is compatible with the prescribed increasing path. A conflict within a half would require \(f(i+1)=f(i)+1\), forbidden by the residue rule, or the identical condition on its inverse. At the interface an edge that maps onto any path edge points in reverse index order, as required. Fixing the path therefore costs at most \(n-1\) binary choices for each candidate.

For completeness, the multiplicity with which these choices count one tiling is at most exponential in \(n\). All anti-automorphisms form one coset of \({\rm Aut}(T)\). Here is an elementary bound \(|{\rm Aut}(T)|\le 256^n/(n+1)^2\). Choose a site of median outdegree \(h\). Among the sites of degree at most \(h\), summing their internal arcs shows \(h\ge(\lceil n/2\rceil-1)/2\); the same argument in the converse gives the corresponding bound for \(n-1-h\), choosing either median in the even case. Thus \(h+1,n-h\ge(n+1)/4\). The stabilizer embeds in the product of the automorphism groups of its two neighborhoods, and the orbit size is at most \(n\). The claimed bound follows inductively because
\[
     \frac{n(n+1)^2}{(h+1)^2(n-h)^2}\le\frac{256n}{(n+1)^2}\le256 .
\]
The empty tournament starts the induction.

The lower and upper incidence estimates, together with the factorial estimate \(\log_2(m!)=m\log_2 m+O(m)\), give
\[
        \log_2 S=\tfrac12(E+m)+\tfrac n2\log_2 n+O(n).
\]
This exceeds \(\log_2 B\) by \(\tfrac n2\log_2 n+O(n)\), so subtracting the blue tilings has negligible relative effect. Substitution into the flag bounds proves the theorem. The second term comes from the number of ways to pair path positions by a reversing involution; the leading cost is having to match approximately half the free arc orientations.

The same two leading terms hold for the probability of **exactly one** mixed endpoint. Its upper bound is immediate. For the lower bound, the [five-site substitution](METAGRAPH.md) injects the \(S_{n-4}\) self-converse tilings at order \(n-4\) into distinct mixed–paired black lines at order \(n\). Replacing \(n\) by \(n-4\) in \(\log_2 S_n\) changes it by \(O(n)\), so division by the number of paired black lines gives the same asymptotic. Thus this specific line type accounts for the factorial-order correction on its own. The separate construction for two mixed endpoints proves its quadratic exponent; its second-order term is undetermined here.
