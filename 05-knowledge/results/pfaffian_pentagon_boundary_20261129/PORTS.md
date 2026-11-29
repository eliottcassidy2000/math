# An integer selector for the gain of one arc

**PROVED.** On any fixed exterior tournament, prescribe how one endpoint of a new arc sees the exterior. As the other endpoint varies, **half the signed change in the Hamiltonian-path count is an affine subset sum with strictly positive integer weights**. The two endpoint heights themselves are quadratic submodular functions with identical quadratic parts. Thus an exact unit crossing around a prescribed even integer has a linear gain equation and one quadratic height equation on the same binary variables. This works for an arbitrary exterior, including hosts with overlapping directed cycles. It builds on the [two-fragment seam calculation](../chanpak_midpoint61_latin_20261125/SEAM.md) and interfaces with the [transitive-block grammar](BOUNDARY.md).

## Endpoint data and exact gains

Let \(W\) be the labeled exterior. Give the two new sites outgoing bit vectors \(a,b\in\{0,1\}^W\), with a one at \(i\) meaning that the site beats \(i\). Orient their mutual arc from the first site to the second and call its Hamiltonian-path count \(H_0(a,b)\). Reversing just this arc gives \(H_1(a,b)\). Use commuting variables \(x_i\) satisfying \(x_i^2=0\) over the integers. For each \(i\in W\), form \(E_i\) and \(S_i\) by summing the monomial of the support of each nonempty directed path in \(W\) that ends or starts at \(i\), respectively. Define
\[
 L_a=1+\sum_i(1-a_i)E_i,\qquad R_a=1+\sum_i a_iS_i .
\]
A path using the mutual arc splits into a possibly empty path before its two endpoints and another after. Multiplication enforces disjoint supports. Paths avoiding the arc cancel, giving the simultaneous difference on every induced exterior \(U\subseteq W\):
\[
 [x_U]D_{ab}=H_1(a|_U,b|_U)-H_0(a|_U,b|_U),
 \qquad D_{ab}=L_b R_a-L_aR_b.
\]
Here the heights on the right use exterior \(W[U]\).

Fix \(a\) and define
\[
 w_i(a)=\tfrac12[x_W](E_iR_a+L_a S_i).
\]
These numbers are nonnegative. They are integers because twice each one is the difference of two gains, and Rédei's theorem makes every gain even. They do not depend on \(a_i\) itself, since \(E_iS_i=0\). Subtracting the two forms and using \(D_{aa}=0\) gives
\[
 \frac{H_1(a,b)-H_0(a,b)}2
       =\sum_i(a_i-b_i)w_i(a).
\]
With \(C=\sum_i a_iw_i(a)\), exactly \([z^{C-d}]\prod_i(1+z^{w_i(a)})\) second ports have gain \(2d\) (out-of-range coefficients are zero). Each integral gain decision on this host is an ordinary subset-sum problem. For instance, a one-for-one exchange of an outgoing neighbor \(i\) for an incoming neighbor \(j\) gives gain \(+2\) exactly when \(w_i(a)=w_j(a)+1\).

**A lower bound from deleting a site.** For every exterior site \(i\),
\[
                              w_i(a)\ \ge\ H(W-i),
\]
with the empty path counted once. Indeed \(2w_i(a)\) counts paths on \((W-i)\cup\{a,i\}\) with \(a,i\) consecutive, allowing both orders inside the pair. Every Hamiltonian path \(p_1,\ldots,p_k\) of \(W-i\) admits at least two insertions of this pair. Put \(u_j=[p_j\to a]\), \(v_j=[p_j\to i]\), and \(t_j=u_j+v_j\). Across both orders there are \(2-t_1\) start insertions, \(t_k\) end insertions, and
\[
 u_j(1-v_{j+1})+v_j(1-u_{j+1})\ \ge\ t_j-t_{j+1}
\]
insertions between successive sites. The lower bounds telescope to two. For the empty path both orders work directly. Deleting the pair recovers the starting path, making the count injective across paths. Other paths counted by the product can have a backward gap after deletion. A transitive exterior, with \(i\) last and a port losing to the entire exterior, attains equality at one.

Consequently each prescribed-gain family of second ports is an antichain in the Boolean lattice, of size at most \(\binom{|W|}{\lfloor |W|/2\rfloor}\) by Sperner's theorem. If the two ports have comparable outgoing sets and the flip has magnitude two, they differ at exactly one site \(i\) and \(W-i\) is transitive. In particular two vertex-disjoint directed triangles in the exterior force every unit crossing to use **incomparable** port sets. Their gains arise by compensating positive weights on the two sides. This gives a structural exclusion for perfect-number crossings independent of congruence or tournament order.

For fixed \(a\), expand \(H_0(a,b)\) in the outgoing bits of \(b\). A Hamiltonian ordering has at most one site immediately before \(b\) and one immediately after it. With distinct exterior neighbors \(i,j\) its indicator contributes a nonnegative multiple of \((1-b_i)b_j\). With fewer exterior neighbors the dependence is linear or constant. Hence \(H_0\) is multilinear of degree at most two and every mixed coefficient is nonpositive. The same proof holds for \(H_1\), and their linear difference gives identical mixed coefficients. Values at zero, singletons and pairs recover every coefficient explicitly. For any even target \(N\), the required physical flip with oriented counts \(N-1,N+1\) exists for this \(W,a\) exactly when
\[
 \sum_i b_iw_i(a)=C-1,\qquad H_0(a,b)=N-1
\]
has a binary solution. The first equation can be exhausted before testing the second. Establishing solutions over suitable hosts for all desired \(N\), including \(2^{60}(2^{61}-1)\), is a separate existence problem.

## All unit crossings with comparable neighborhoods

**PROVED, all orders.** Suppose the sets of outside vertices beaten by the two endpoints are comparable under inclusion. Flipping their mutual arc changes the count by exactly two **if and only if**, after stripping off an initial and a final transitive ordered summand, the remaining tournament is one of the cores described below. The possible unordered pairs of exact counts are
\[
            \{1,3\},\quad\{3,5\},\quad\{9,11\},\quad\{13,15\}.
\]
Every pair occurs. In particular any unit crossing with midpoint above 14, including a crossing at the exponent-61 perfect number, must have an exterior site beaten only by the first endpoint and another beaten only by the second.

To prove completeness, comparability and the lower bound show that the two port masks differ only at a site \(i\) of weight one. The tournament \(W-i\) is transitive. Read its unique order \(p_1,\ldots,p_k\), writing each site as the two bits \((u_j,v_j)=([p_j\to a],[p_j\to i])\). There are exactly two permitted insertions in total, including all paths in which the remaining sites appear in two increasing fragments. Such a path with a backward gap can exist for indices \(r<l\) precisely when
\[
                        u_l(1-v_r)+v_l(1-u_r)>0.
\]
Indeed end the first fragment at \(p_l\), start the second at \(p_r\), place all sites earlier than \(r\) in the first and all later than \(l\) in the second, then allocate intermediate sites freely in increasing order. Conversely every backward gap has this form. For an increasing split the excess beyond the two guaranteed insertions is a sum of the same expressions with \(l=r+1\), by the telescoping count. Thus weight one is equivalent to \(u_l\le v_r,\ v_l\le u_r\) for every \(r<l\).

These inequalities force a prefix of \(11\)'s, followed by zero, one or two mixed symbols, then a suffix of \(00\)'s. Neither mixed symbol can repeat, and either order of two different mixed symbols works. The prefix beats the rest of the full tournament and the suffix loses to it; each has exactly one spanning path, so both are ordered padding. The core retains the two ports, \(i\), and the mixed symbols. In the table \(a_i=1\) means that the first port beats \(i\); the second has the opposite bit there and agrees at the mixed sites.

| Mixed word in the core | Before and after when \(a_i=1\) | When \(a_i=0\) |
|---|---|---|
| empty | \(1,3\) | \(3,1\) |
| \(10\) or \(01\) | \(3,5\) | \(5,3\) |
| \(10,01\) | \(9,11\) | \(11,9\) |
| \(01,10\) | \(13,15\) | \(15,13\) |

The entries follow by listing the Hamiltonian orderings of each displayed core on three to five vertices. The [replay](port_gains.py) enumerates the ten labeled cases in the table. The reduction to these cases applies at every order. Above the four small midpoints, the exact gain equation requires cancellation between two nonempty sets of positive weights; this restricts the choice of the two flanks before any modular filtering.

**The directed square forced by a large crossing.** Incomparability says exactly that the arc is a diagonal of a directed four-cycle shared by the two tournaments. An outside site \(x\) beaten only by \(a\) supplies \(a\to x\to b\); a site \(y\) beaten only by \(b\) supplies \(b\to y\to a\). Together they give \(a\to x\to b\to y\to a\), independently of the diagonal and of the direction between \(x,y\). The converse reads the two sides of such a cycle. There are exactly \(|a\setminus b|\,|b\setminus a|\) four-site supports of this type, identifying masks with their outgoing sets. The induced tournament on each support has five Hamiltonian paths on either side of the flip: both are the unique strongly connected four-vertex tournament. Thus **every** unit crossing beyond midpoint 14 changes an arc which is locally neutral on a shared directed square. This common four-cycle lies in the tournament. It is a different object from a square of disjoint marked cycles in a Moore search.

## Transitive exteriors give binary weights and exact reflected pairs

On a transitive exterior \(p_0\to p_1\to\cdots\to p_{n-1}\), the weights have the explicit form
\[
       w_i(a)=1+\sum_{r=0}^{i-2}2^{i-r-2}a_r+
                       \sum_{l=i+2}^{n-1}2^{l-i-2}(1-a_l).
\]
In the two-fragment count above there are \(2^{l-r-1}\) assignments with a backward gap \(r<l\) in the ordered list with \(i\) removed. Consecutive positions in that list contribute one further copy of their term through the increasing splits. For two positions before \(i\) the allowed-order count is \(a_r\); after \(i\) it is \(1-a_l\); across \(i\) it is zero. Summing the geometric weights for each fixed \(r\) or \(l\), and dividing by two, gives the formula.

Two small applications show where cancellation begins. Direct the six labels \(0,\ldots,5\) from larger to smaller except for \(0\to2,0\to5\). Reversing \(0\to2\) takes \(15\) to \(17\) and the arc is the diagonal of exactly one shared directed square. With exceptions \(0\to5,1\to3\) instead, reversing \(5\to1\) takes \(27\) to \(29\), crossing the perfect number \(28\). With exterior labels \(0,2,3,4\) the weights in this second case are \(4,2,2,3\); its half-gain is \(2+3-4=1\).

**A family at every scale.** Let \(s\) be any binary word of length \(k\) and \(s^*\) its reversed bitwise complement. Use the outgoing patterns
\[
                    a=s\,1011\,s^*,\qquad b=s\,1101\,s^* .
\]
The same physical flip gives gain \(+2\) on each of these \(2^k\) labeled inputs. Indeed \(i=k+1\) changes from zero to one and \(i+1\) from one to zero. In the weight formula let \(P_i\) be the prefix sum and \(Q_i\) the suffix sum. Reflection gives \(P_i=Q_{i+1}\), and \(P_{i+1}=2P_i+1,\ Q_i=2Q_{i+1}\) from the two outside central bits. Hence \(w_{i+1}-w_i=1\). Every flip in this family has exactly one shared directed square with the two ports opposite.

The midpoint can be calculated in linear time in the word length in integer arithmetic. For each order of the two ports assign every exterior site, in increasing order, to one of the three runs before, between or after them. Keep the last comparison for the first two runs and the first comparison for the last two. An empty middle run uses the directed arc between the ports. All paths with nonempty middle run survive reversal. The [transfer program](reflected_ports.py) implements these conditions directly. With \(k=9\) the 512 words realize every even midpoint residue modulo 128.

Write \(N(s)\) for the midpoint. Two infinite subfamilies have explicit growth laws. For \(k\ge1\),
\[
\begin{aligned}
 N(1^k)&=54-250\,2^k+128\,3^k+298\,4^k-388\,6^k+162\,9^k,\\
 N(1\,0^k)&=2+80\,2^k+202\,4^k.
\end{aligned}
\]
In each family there are two variable transitive blocks of size \(k\), with uniform external comparisons. Each can occur in at most three runs, since deleting the two ports leaves three increasing fragments. With \(h\) nonempty runs of one block, their ordered fillings are \(h!{k\brace h}\), a linear combination of \(1^k,2^k,3^k\) for positive \(k\). Contract the maximal runs of both blocks in a path. There are finitely many resulting words, independent of \(k\). Thus the common-width midpoint lies in the span of the six exponential functions with bases \(1,2,3,4,6,9\). Their Vandermonde matrix at \(k=1,\ldots,6\) is nonsingular. The six transfer evaluations for each family in the replay prove the displayed coefficients.

The first midpoint has 2-adic valuation exactly three for \(k\ge3\): modulo 16 its surviving terms are \(54+128\,3^k+162\,9^k\equiv8\). The second midpoint is \(2\bmod8\) for all \(k\ge1\). Both give unbounded exact consecutive-odd pairs; these two simple word patterns also explain why an exact gain alone can systematically miss the perfect-number midpoint.

## A Pfaffian identity that survives the paths

On any menu of hypothetical ports on the *same* exterior, the matrix of square-free gain polynomials has entries \(D_{ab}\). Its four-port Pfaffians vanish identically:
\[
                D_{ab}D_{cd}-D_{ac}D_{bd}+D_{ad}D_{bc}=0 .
\]
This follows by substituting the two coordinates \(L,R\) and canceling. In particular the alternating sum over all fifteen pairings of any six ports also vanishes by Pfaffian expansion. This provides a different use of the fifteen matching signs from the signed Petersen cover. It gives an exact cancellation for *physical flip gains*, with each exterior site allocated to at most one factor. The cover records individual term signs of a six-site tournament. A port here records all incoming and outgoing boundary paths in its exterior.

The support convention matters. Extracting one full-set coefficient in each entry separately can give nonzero scalar Pfaffians. Take the transitive exterior \(2\to1\to0\), \(2\to0\), and four outgoing port sets \(\varnothing,\{0\},\{1\},\{2\}\). The six full-exterior gains in lexicographic pair order are \((-2,-2,-4,0,0,-2)\), whose four-port Pfaffian equals 4. The valid scalar equation sums instead over complementary exterior subsets across the two factors. The [direct replay](port_gains.py) enumerates Hamiltonian orderings for every exterior of size at most three, every pair of port masks, and every four-port menu of distinct masks, including this counterexample.

