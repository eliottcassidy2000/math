# Clean dyadic ray primes come in pairs, with an exact density

2026-12-10 · ramanujan. **PROVED.** Refines the [tame partition realization](cyclotomic_ray_partition_realization_all_phase_orders_20261210.md) for the fixed base \(K=\mathbb Q(\zeta_w)\), \(w=2^a\ge4\). The new features are rational prime density, exact packing over a rational prime, and a description of the unit relations when the other places over the same prime are used. No effective least-prime bound is asserted.

Put \(s=w/4=[K^+:\mathbb Q]\). Fix the positive real embedding convention on \(F=K^+\). Call a degree-one prime **clean** if its residue multiplicative group has \(2\)-primary order exactly \(w\) and every real unit positive in the fixed embedding has trivial projection to that \(2\)-primary factor. A rational prime admitting a clean place admits **exactly two**, exchanged by complex conjugation. For each odd \(t\) modulo \(w\), the clean rational primes in the class
\[
                     \ell\equiv1+wt\pmod{w^2}
\]
have natural density \(1/(2w^s)\) among all rational primes, and conditional density \(s/w^{s-1}\) within that class. The total rational-prime density is \(s/w^s\). It equals \(1/4,1/32,1/16384\) for \(w=4,8,16\).

## Real signs are independently readable

Every unit of \(K\) is a root of unity times a real unit. Indeed \(u/\overline u\) is a root of unity by the all-conjugates absolute-value criterion. If its exponent in \(\mu_w\) were odd, multiply \(u\) by a root of unity to make the ratio \(\zeta_w\). Then \(u/(1+\zeta_w)\) is real but has odd normalized valuation at the unique prime over 2: \(1+\zeta_w=(1-\zeta_w^2)/(1-\zeta_w)\) has valuation 1 and the relative ramification index of \(K/F\) is 2. This is impossible. An even ratio can be made 1 by multiplying by a root of unity. It follows that \(U_K=\mu_w\times U_{F,+}\), where \(U_{F,+}\) is the real unit subgroup positive at the chosen embedding.

We give a direct signature proof for this tower. For \(w\ge8\), the real cyclotomic unit
\[
                         c_3=1+\zeta_w+\zeta_w^{-1}
\]
has negative sign at an odd number of real embeddings. Label those by odd \(g\) with \(1\le g<w/2\): the sign of \(c_3\) is the sign of \(\sin(3g\pi/w)/\sin(g\pi/w)\), negative precisely for \(g>w/3\). The number of negative signs is \(w/4-\lfloor(w+3)/6\rfloor\), odd because \(w/4\) is even and \(w\equiv4,8\bmod12\). The cyclic Galois group of \(F/\mathbb Q\) has order \(s\), a power of two. Its binary group ring is \(\mathbb F_2[T]/((T-1)^s)\); a vector of odd weight is a unit. Thus the translates of the sign vector of \(c_3\) span the whole binary signature space. For \(w=4\), use the sign of \(-1\).

In particular different real embeddings are separated by unit signs. Also the conjugates of \(c_3\) generate \(U_F\) **modulo \(w\)-th powers** for \(w\ge8\): their signatures show that they span \(U_F/U_F^2\), which has dimension \(s\) by the unit theorem, and surjectivity modulo 2 for a finitely generated abelian group implies surjectivity modulo \(2^a\). For \(U_{F,+}\) use the same conjugates adjusted by their signs at the chosen embedding. An even power is positive, so this adjustment gives the full positive subgroup modulo \(w\)-th powers.

## Packing and Chebotarev count

Let \(\ell\) split in \(K\), with \(v_2(\ell-1)=a\), and take one clean place. At that place any real unit projects to its sign at the chosen embedding, since its positive part projects to 1 and \(-1\) already lies in the primary factor. At a conjugate place, the same assertion holds with the conjugate real embedding. Label the places by that embedding, so each real label has two places. Since the sign characters are all distinct, the two places of the original label are exactly the clean ones.

For the density set \(L=K(U_K^{1/w})\). The unit group modulo \(w\)-th powers injects into \(K^\times/K^{\times w}\) by finite valuations. Its size is \(w^s\), using the splitting above and the free rank \(s-1\). Kummer theory gives \([L:K]=w^s\), and \(L/\mathbb Q\) is Galois. For a fixed odd \(t\) there is exactly one element of \(\operatorname{Gal}(L/K)\) pairing trivially with \(U_{F,+}\) and pairing with \(\zeta_w\) to \(\zeta_w^t\). Over \(\mathbb Q\) it has \(s\) conjugates, because its real-unit character has exactly the \(s\) distinct embedding signs above (raising \(-1\) to an odd power changes nothing). The exponent \(t\) on \(\zeta_w\) is unchanged by conjugation: the action on the argument and on the value cancel. Restricting to the subfield \(\mathbb Q(\zeta_{w^2})\) gives rational Frobenius \(1+wt\bmod w^2\). The residue power criterion for Kummer Frobenius identifies this conjugacy class with exactly the asserted clean rational primes. Chebotarev therefore gives \(s/(2s w^s)=1/(2w^s)\) per class; divide by \(1/\varphi(w^2)\) for the conditional density and sum over odd \(t\) for the total. The class count is unconditional.

## Using every place: only the top phase changes

Use any number of rational primes admitting clean places, label all their places as above, and choose any set of marked places. In local coordinates generated by \(\zeta_w\), the root-unit row is all ones. The real-unit rows are precisely \(w/2\) times arbitrary binary functions of the real labels. This holds simultaneously across the different rational primes: all that matters is their common convention for the clean label.

For a block \(B\) of marked places, the ray character group over the Hilbert class field is therefore
\[
 \left\{a\in(\mathbb Z/w)^B:\ 
 \sum_{j\in B}a_j=0\bmod w,\quad
 \sum_{j\in B:\,\mathrm{label}(j)=g}a_j=0\bmod2\ \text{for every }g
 \right\}.
\]
This follows from the same ray class exact sequence as the original realization. If the block has \(n\) sites and \(c\) distinct labels, its character group is
\[
                  C_w^{\,n-c}\times C_{w/2}^{\,c-1}.
\]
Indeed choose one representative per label, use \(n-c\) free coordinates and the \(c\) label totals, and constrain those totals to be even and sum to zero. For a partition board impose the displayed equations block by block. Two locations per rational prime are available without a new unit relation, by using only the clean label. Adding two places from a different label creates a new relation in a single mixed-label block, although relations can be redundant after intersecting views. Crucially every proper divisor \(b\) of \(w\) has **exactly the same character group after the \(b\)-torsion clamp** as the unmarked, zero-sum model on that board: a character killed by \(b\) has all coordinates even, so all signature constraints vanish. Thus packing more sites can corrupt the full phase without changing any lower phase.

## Exact prime control

The [sieve replay](../../04-computation/experiments/cyclotomic_dyadic_ray_prime_supply_20261210.js) tests the adjusted \(c_3\) conjugates in each root-of-unity residue chart. Through two million it gives:

| \(w\) | Primes with \(v_2(\ell-1)=a\) | With two clean places |
| --- | ---: | ---: |
| 4 | 37,300 | 37,300 |
| 8 | 18,519 | 4,630 |
| 16 | 9,287 | 6 |

The first six \(w=16\) rational primes are \(9521,219217,315569,594161,624977,885041\). The output includes a primitive sixteenth root specifying one clean place for each. These are finite counts and examples, not evidence used to prove the density.

References for the tools used: [Sharifi's Kummer pairing notes](https://www.math.ucla.edu/~sharifi/notes/groupcoh.pdf) and [Neukirch's ray class sequence, Chapter VI](https://web.math.ucsb.edu/~agboola/teaching/2021/fall/225A/neukirch.pdf). The arithmetic distinction is between ordinary Dirichlet progressions and the extra Frobenius constraint in \(L\); the density argument does not invoke Dirichlet GRH, and no claim is made that Dirichlet GRH alone gives error terms for these nonabelian Frobenius classes.
