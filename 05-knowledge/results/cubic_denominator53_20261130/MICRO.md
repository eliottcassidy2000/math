# Which small observations determine a Hoffman–Singleton construction?

The six Ogg cut edges leave exactly one binary choice among 144 normalized Hoffman–Singleton matching tables. Reading one more square-sum edge, \(11+53=64\), resolves that choice. This is an exact reconstruction theorem *within the specified family of admissible tables*. We also construct a table outside that family which has all seven readings and the same collection of local tournament-marked Petersen graphs, yet gains 20 directed quadrangles.

## A 10-vertex tournament marks the 50-vertex graph

**CITED and PROVED.** Use five pentagons \(P_h\) with steps \(\pm1\) and five pentagrams \(Q_i\) with steps \(\pm2\), with \(h,i,j,k\in\mathbb F_5\). Join \((P_h,j)\) to \((Q_i,k)\) precisely for \(k=j+M_{hi}\). The standard choice \(M_{hi}=hi\) is Robertson's construction of the Hoffman–Singleton graph. Each pair of blocks, for every value of its shift, induces the Petersen graph. It consists of two pentagons with opposite step types and the matching \(j\leftrightarrow j+M_{hi}\). [Hafner's affine-plane construction](https://doi.org/10.1023/A:1025136524481)

The tournament is the actual punctured Paley tournament on \(\mathbb F_{11}^{*}\). Give \((P_h,j)\) color \(3^j\) and \((Q_i,k)\) color \(-3^k\) in this tournament. The two ends of every edge have distinct colors. Orient the edge by the corresponding tournament arc, positive square difference modulo 11. Each Petersen card now maps bijectively to the ten tournament vertices, with the matching recorded. The resulting 50-vertex orientation has the sparse Moore graph as its support. The inherited \(\{3,10\},\{4,11\}\) construction sits in this same host. Its sites of orders 3 and 10 extend by the same zero vertex to orders 4 and 11. As Hamilton-path *addresses*, these pairs instead represent the two gaps \(H=7,21\) under \((H-1)/2\) or \((H+1)/2\). Recovering a matching table uses the ten named tournament colors and the field coordinates. The two numerical addresses alone do not specify the table. [Nested Petersen–Paley marking](../f1_reciprocity_petersen_paley_20261130/README.md) · [THM-1370, Hamilton-path gaps 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

**PROVED with a finite-exact input.** No triangle can occur in the construction. A four-cycle using two cross edges would need a step of size \(\pm1\) to equal a step of size \(\pm2\), or two different endpoints in one matching to have the same partner. Both are impossible. A four-cycle with four cross edges exists exactly when, for distinct rows and distinct columns,
\[
M_{hi}-M_{h'i}+M_{h'i'}-M_{hi'}=0.
\]
Thus all rectangles having nonzero difference is the exact test. In that case the radius-two ball around every vertex has \(1+7+7\cdot6=50\) vertices. This gives the Moore property.

Translations of the individual block coordinates add row and column constants to the shifts and let us normalize \(M_{0i}=M_{h0}=0\). We fix these origins before taking any readings or coloring the cards. In an admissible normalized array, every nonzero row is a permutation of \(\mathbb F_5\) fixing zero, as is the difference of any two rows (the difference fixes zero). The replay backtracks over the 24 choices for each of four rows and checks pairwise differences. It gives **144** admissible arrays. Independently all are given by
\[
 M_{hi}=a_h b_i,\qquad a,b\text{ permutations of }\mathbb F_5\text{ fixing }0 .
\]
Indeed every such pair passes the rectangle test and the common-scale symmetry gives \(24^2/4=144\) arrays. We count arrays with named rows, columns and fixed origins. Relabeling blocks gives the same abstract Hoffman–Singleton graph.

No fixed four cells suffice to distinguish all 144 admissible arrays. Checking the \(\binom{16}4\) possible informative choices gives at most 120 readings. Five suffice, for example \((1,1),(1,2),(1,3),(2,1),(3,1)\). The permutation constraints recover the missing nonzero value in the first row and first column. Then every value is \(M_{h1}M_{1i}/M_{11}\). [Exact enumeration and independent tensor test](micro.py)

## The single unresolved choice after six Ogg contacts

**PROVED.** Given a square-sum edge \(p<q\), read the shift at the cell \((p\bmod5,q\bmod5)\). The marking uses the prime values and their increasing order. The cut from \(A=\{2,3,5,7,11,13\}\) in the fifteen-prime Ogg tree is

| To the outer layer | Cut edges |
|---|---|
| \(17,19,23,31,47\) | \(2-23,\ 2-47,\ 5-31,\ 13-23\) |
| \(29,41,59,71\) | \(5-59,\ 7-29\) |

The effective cells are \((2,3),(2,2),(2,4),(3,3)\). The other two are in the zero row. The first three recover all of row 2 by exclusion. The fourth recovers row 3 by its scalar ratio to row 2. Rows 1 and 4 have exactly the two remaining scalars in an unknown order. Therefore the response has exactly two realizations, interchanged by the transposition of these rows, for each of its 72 possible values. A single observation in either row at any nonzero column identifies the whole table.

Applying that criterion to the first 25 prime values gives:

| New edge out of the first six | Shift cell | Possible readings including the old six |
|---|---|---:|
| \(2-79\) | \((2,4)\) | 72 |
| \(3-61\) | \((3,1)\) | 72 |
| \(3-97\) | \((3,2)\) | 72 |
| \(11-53\) | \((1,3)\) | **144** |
| \(11-89\) | \((1,4)\) | **144** |

The test explains exactly why 53 appears in this graph construction and why 89 works equally well. Here 53 is a prime vertex of a square-sum graph, and its residue modulo 5 specifies a column. The test supplies no homomorphism of the genus-17 Jacobian. [Ogg support, tree and its first-25 extension](../ogg25_moser_marked_zeta_20261130/README.md)

**Hostile test.** Start from \(M_{hi}=hi\) and swap \(M_{11}\) with \(M_{14}\). This leaves the six Ogg observations and the \(11-53\) observation intact. The multiset of the 25 *fully tournament-colored* Petersen cards is unchanged, because each colored card is determined by its shift and the shifts were permuted. Direct edge enumeration yields 35 undirected four-cycles, 20 of them directed in the punctured-Paley orientation. The original graph has none. If just one shift is changed, 4 affected rectangles acquire zero difference and each yields 5 actual four-cycles. Thus a one-cell change produces exactly 20 *undirected* four-cycles. The seven observations reconstruct the global table once the rectangle condition has been established.

## The first 24 prefixes and the Collatz clock

**FINITE-EXACT.** On integer square-sum prefixes \(Q_n\), keep the same ordered residue-cell measurement. At sizes \(1,3,6,7,9,13\) the number of distinguishable admissible tables first reaches \(1,4,16,64,120,144\), respectively. From \(Q_{12}\), the new edge \(3-13\) alone raises 120 to 136. The other new edge \(12-13\), with \(12+13=25\), already gives all 144. Thus the first 12 sites are one observation short of universal recovery for this particular code. The proposed block sizes \(12,4,3,4,1,1\) sum to 25. As successive blocks of the ordinary prefixes they end at \(12,16,19,23,24,25\) and the response counts there are \(120,144,144,144,144,144\). The underlying graph continues to acquire edges after this measurement saturates. The rank-24 lattice interpretation uses the zero-sum lattice on the 25 sites. [Square-sum birth, block and Leech comparison](../square_sum_345_leech_divisor_balance_20261130/README.md)

**PROVED.** For the one-halving Collatz step, \(x\bmod48\) is equivalent to the first four shortcut parity bits together with \(x\bmod3\). The length-four word \(w\) determines the affine map \(T^4(x)=(3^{r}x+B_w)/16\), where \(r\) counts its odd steps. The parity trace modulo \(2^k\) is bijective by induction: adding \(2^k\) preserves the first \(k\) bits and changes \(T^k(x)\) by the odd integer \(3^r\). Therefore \(x\) and \(x+48\) have the same entire four-bit record with tag and opposite fifth bits. This construction of every finite word is compatible with an inverse limit on the 2-adics. [Bernstein–Lagarias, *The \(3x+1\) conjugacy map*](https://websites.umich.edu/~lagarias/doc/bernstein.pdf) · [Earlier synchronized branch calculation](../collatz48_branch_nemenyi_probe_20261130/README.md)

This works on rational parameters having denominator 53, through their residues at 2 and 3. For example \(1/53\) and \(2545/53=1/53+48\) both read \(1001\) in time order. Their four-step images are \(37/53\) and \(1468/53\), with opposite parities. On each affine branch of the shortcut map a denominator divisible by 53 persists, since the factors 2 and 3 are units there. The finite-state recipe generates longer words when supplied with successive higher bits. For the Hoffman–Singleton chart the comparable input is the rectangle law plus enough shift readings to separate the admissible tables.

## An arithmetic \(3\to5\) with specified splitting field

**PROVED.** Use the five geometric points of the finite algebra \(\mathbb Q\times\mathbb Q(i)\times\mathbb Q(i)\). Over an odd prime inert in \(\mathbb Q(i)\) Frobenius has cycle type \((1,2,2)\), hence three orbits and one rational point. Over a split prime the five singleton orbits are all rational. Thus \(3\to5\) is an actual change in the *number of orbits* from prime 3 to prime 5, also from 3 to 53. In the distinct quadratic field \(\mathbb Q(\sqrt2)\) carrying the six elliptic branch labels, both 5 and 53 are inert. These facts follow from the square tests for \(-1\) and \(2\) in the indicated residue fields.

Every edge between two odd prime values of the square-sum graph has one Gaussian-split and one Gaussian-inert endpoint, because an even square is zero modulo 4. On the six oriented Ogg contacts the types in source-to-target order are three split-to-inert, one inert-to-split, and two ramified-to-inert edges starting at 2. This arithmetic coloring detects an actual constraint. The \(4+2\) from the named Ogg layers cuts the same six edges in a different way.

Reproduce all finite tables and the two directed-graph controls with \(\texttt{python3 micro.py}\) in this directory.

For these same prime labels, the Collatz block update on \(x=r+48h\) is \(T^4(x)=T^4(r)+3^{s+1}h\), where \(s\) counts the odd steps in the four-bit word. It can be iterated once the successive digits of \(h\) are supplied. On the actual Ogg tree the fifth parity distinguishes \(11\) from \(59\), and \(23\) from \(71\); each pair had been collapsed modulo 48. [Four-bit lift and the two Ogg carries](../collatz48_ogg_carries_hoffs_ten_20261130/README.md)

There is also a direct arithmetic use for the inert/split distinction in the cubic problem. Because the nodal attaching value \(P\) is twice a rational point, a multiplier taking it to \((0,0)\) forces a square root of \(-1\) in the residue field. The multipliers 3 and 5 produce different explicit supports of such primes, and only the latter includes 29 and 53. [Elliptic calculation](STAR.md#why-the-multipliers-three-and-five-see-different-primes)
