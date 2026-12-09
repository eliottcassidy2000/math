# Even and odd metagraphs: exact shell buckets and the blue-loop terrace dictionary

Use the repository's antipodal tiling metagraph. A tiling is a labelled tournament on the fixed spanning path \(0\to1\to\cdots\to n-1\); take one bit for each other comparison. The map \(\iota\) flips every such bit. Reflection \(\sigma\) reverses labels and takes the converse, hence permutes the bits. A blue line is a pair \(\{t,\iota t\}\) with both presentations fixed by \(\sigma\). For \(n\ge3\), the long endpoint chord is fixed by \(\sigma\) but flipped by \(\iota\), so no antipodal line is fixed by endpoint exchange under reflection.

The [prior bucket ledger](../metagraph_natural_number_bucket_ledger_20261208/README.md) records paths/aut order and blue/black sheet incidence. This packet adds a parity-separated **list of integer changes** that is computable without class canonicalization and a classification of the even blue loops. The conventional black twin and crossed-twin routing buckets still matter; the new list does not reconstruct class incidence by itself.

## 1. One shell: the triangle change is an endpoint statistic

Let \(c_3(t)\) count directed triangles, and \(d_0,d_{n-1}\) be the outdegrees at the ends of the fixed path. Then
\[
 \delta(t)=c_3(\iota t)-c_3(t)=d_0-d_{n-1}-1.
\]
Indeed \(\overline{\iota t}\) is obtained from \(t\) by reversing just the spanning path, so it changes only the two endpoint degrees, by \(-1,+1\). In a tournament \(c_3=\binom n3-\sum_v\binom{d_v}2\): every transitive triple has a unique two-outgoing vertex. Converse preserves triangles, proving the identity.

Delete both endpoints to expose the next central path, and repeat. Label each layer by \(j=n,n-2,\ldots\ge3\), so the two parities have independent recurrences, starting from orders 2 and 3 (order 1 could instead be the trivial odd seed). At size \(j\), let \(\nu_j\) count disagreeing reflected bit-pairs in that **shell**, not the whole central tiling. All pairs in the shell come from one left-end spoke and its reflected right-end spoke. In ascending bit order their contribution to \(\delta_j\) is \(-1,+1,0,0\) for \(00,11,01,10\) respectively. The fixed long chord contributes \(-1\) or \(+1\). Thus a complete ordered-presentation bucket is the list
\[
 ((\delta_n,\nu_n),(\delta_{n-2},\nu_{n-2}),\ldots),
\]
with independent shell generating factors
\[
 B_j(z,w)=(z+z^{-1})(z+z^{-1}+2w)^{j-3},\qquad
 [z^\delta w^\nu]B_j=
 \binom{j-3}{\nu}2^\nu\binom{j-2-\nu}{(j-2-\nu+\delta)/2}.
\]
An inadmissible binomial is zero. All inner shell data survives deleting the endpoints; this is an exact recurrence on buckets for *presentations*, not a factorization of the class-routing matrix.

Under \(\iota\), every \(\delta_j\) reverses sign and every \(\nu_j\) stays put. Under \(\sigma\), the entire list stays unchanged. For line buckets, identify a list with its simultaneous sign reverse, then divide its presentation count by two. If recording black twin pairs once, divide by four instead for a nonblue list. If the list is all zero in its first coordinates, do not add its reflected count twice. Blue is exactly \(\nu_j=0\) for all \(j\).

Consequences:

- At **odd** \(j\), a line crosses the triangle-parity buckets exactly if its outer shell \(\nu_j\) is even. In particular blue is bipartite and has no loop.
- At **even** \(j\), a line crosses the triangle-parity buckets exactly if \(\nu_j\) is odd. Every blue line stays in one parity bucket. A blue line can have *zero exact triangle change* if and only if \(d_0=j/2\). Their proportion among all blue lines is \(\binom{j-2}{(j-2)/2}/2^{j-2}\). Zero change is **not** the same as a loop: at order six, 12 blue lines are neutral, and 10 connect distinct classes.
- At even sizes, there are \(k(k-2)+1=(k-1)^2\) reflected pairs in the whole tiling for \(j=2k\); at odd sizes \(j=2k+1\) there are \(k(k-1)\). The shell rule explains where those pairs reside. The outer parity buckets respond to a disagreement in the outer shell, not an inner one.
- At class level the departure list for just \(\delta\) can be computed from the ordered Hamilton endpoint matrix of \(T\), by collecting \(d_u-d_v-1\) with weight \(\#\{\text{Hamilton paths starting at }u\text{ and ending at }v\}/|\mathrm{Aut}(T)|\). Do the two converse sheets separately or add their rows. The total of the row remains the familiar tiling bucket. This does not label the destination class.

## 2. Even blue loops are a circular-distance problem

**Classification.** Let \(n=2k\), \(k\ge2\). Every blue loop admits an isomorphism \(\tau:t\to\overline{\iota t}\) commuting with label reflection \(\rho(i)=2k-1-i\). Every such \(\tau\) is a full \(2k\)-cycle, with \(\tau^k=\rho\). For a given \(\tau\) there is exactly one allowed tiling if the first-half spine edges have all cyclic distances \(1,\ldots,k-1\) when measured around \(\tau\), and no allowed tiling otherwise. The center spine edge is automatically at distance \(k\).

**Why one can require commuting.** A blue endpoint has the anti-automorphism \(\rho\), as does the path-reversed board \(\overline{\iota t}\). Tournament automorphism groups are odd: an involution would swap the endpoints of some comparison. The group of automorphisms and anti-automorphisms has order twice an odd number, so its involutory anti-automorphisms are conjugate by an automorphism (Sylow; an odd-coset conjugator can be adjusted by the involution itself). Adjust an isomorphism by a target automorphism to intertwine \(\rho\). Since a blue endpoint is self-converse, the result applies precisely to loops of the merged graph, including genuine multiplicity.

**Why the transport must be one full cycle.** Write \(F\) for the path comparison set, and use oriented comparison bits \(b(x,y)\), so \(b(\rho x,\rho y)=1-b(x,y)\). The transport equation is
\[
 b(\tau x,\tau y)=b(x,y)\oplus [\{\tau x,\tau y\}\in F].
\]
Fold unordered comparisons by \(\rho\). Among the mirror vertex-pairs, \(\tau\) is a signed permutation. A pair cycle is *negative* when a vertex returns to its mirror after one turn through the pair cycle; otherwise it is positive. On the orbit of diameter comparisons of a pair cycle, the transport equation requires an odd number of path defects for a negative cycle, an even number otherwise. There is just one diameter in \(F\), the central path edge. Therefore exactly one pair cycle is negative and it contains the middle pair.

Suppose that negative cycle contains \(a\) mirror pairs. Within the resulting \(2a\)-cycle, at each circular distance \(d=1,\ldots,a\) there is one orbit of folded comparisons. After \(a\) steps, each oriented comparison reflects (including the diametric one), requiring an odd number of path defects in **each** orbit. That uses at least \(a\) folded spine edges inside the negative block. The folded spine is a simple path on \(k\) pair sites plus a loop at its final site. A subset of \(a\) sites containing the final site has \(a\) internal edges only if it is the entire final interval of \(a\) sites. If that interval were proper, exactly one folded path edge would cross from it to the positive blocks. But an edge orbit joining the negative block to a positive block can neither swap its endpoints nor return as the simultaneous reflection: a vertex in a positive pair cycle never reaches its mirror. Its defect parity must therefore be even. The lone crossing is impossible. This proves \(a=k\).

**Sufficiency and recovery.** On a full cyclic transport with \(\tau^k=\rho\), every distance orbit must meet the folded spine an odd number of times and there are exactly \(k\) spine edges in the fold. This is equivalent to using every distance once. Assign the bit on the spine representative at each distance to point along the actual named path. The transport equation then determines that distance orbit, and the odd defect count yields precisely the anti-symmetry required after \(k\) shifts. At distance \(k\) it also gives the required endpoint swap. Thus all comparisons are forced, with no need to canonicalize another tiling.

## 3. The counting bucket is a signed lift of a terrace

Give site 0 circular address \(0\) and site \(i<k\) address \(x_i\in\mathbb Z/(2k)\) along \(\tau\); site \(2k-1-i\) is at \(x_i+k\). A valid list is exactly a signed ordering of steps \(1,\ldots,k-1\) whose partial sums are distinct modulo \(k\). Reducing those sums modulo \(k\) gives a normalized [terrace of the cyclic group](https://eprints.gla.ac.uk/47296/): the signed forward and backwards differences together contain each nonzero residue twice. Conversely each such terrace has exactly \(2^{\lfloor k/2\rfloor}\) signed lifts. For a residue class of distances \(\{d,k-d\}\) with \(d\ne k-d\), order its two distinct labels in either way, after which signs are determined. The single midpoint step when \(k\) is even has two possible signs.

Thus a modular-clock object on \(k\) sites parametrizes the entire even-blue-loop **transport** bucket at \(2k\). For actual lines, reconstruct the tiling from each lift, discard duplicate words, and divide by two for antipodes. Equivalently weight each reconstruction by the reciprocal of the number of commuting transports for its word, then divide by two. That number is the size of the automorphism subgroup commuting with \(\rho\); no global rigidity claim is required. Opposite signed lifts give paired words at the two ends of a line. The ordinary zigzag \(0,k-1,1,k-2,\ldots\) gives at least one loop for every even \(n\ge4\).

Complete counts of blue **lines that are loops**, not the number of class nodes carrying loops:
\[
\begin{array}{c|rrrrrrrrr}
n&4&6&8&10&12&14&16&18&20\\
\text{blue loops}&1&2&4&24&88&288&1856&11232&97088
\end{array}
\]
No repeated reconstructed words occur in these orders. This is finite-exact through order 20, not a claim that every size has no duplication. At order six a neutral nonloop is given by outgoing masks \((42,4,41,18,39,10)\) and \((22,60,24,49,32,5)\), each with six directed triangles. This separates zero triangle flow from the terrace-qualified return.

The list format now distinguishes three useful losses: forgetting the parity changes, forgetting the endpoint classes, and forgetting the actual cyclic transport. Odd orders rule out the last kind of return altogether. Even orders have an exact return dictionary based on a folded cyclic distance list rather than a simple doubling pattern.
