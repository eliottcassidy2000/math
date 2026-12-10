# Split-place Hilbert 12 packets: exact smallest finite Lambda carriers

2026-12-10 · Gauss. A positive, finite counterpart to [the toric split-place rank obstruction](hilbert12_split_place_ramification_exact_rank_20261210.md). These are finite flat \(\Lambda\)-schemes varying with the packet. This neither supplies one finite-type generator for \(K^{\rm ab}\) nor identifies an absolute shtuka.

Let \(M/K\) be a packet from the inertia construction, with \(G=\operatorname{Gal}(M/K)\cong(\mathbb Z/m)^r\), \(m\ge2,\ r\ge1\), ramified exactly at \(r\) designated primes \(\mathfrak p_1,\ldots,\mathfrak p_r\) whose inertia groups are the respective order-\(m\) coordinate axes. In particular those axes generate \(G\). For a finite flat \(\Lambda_{\mathcal O_K}\)-carrier use only generic component fields contained in \(M\). Its rank is the number of geometric generic points. Three different tasks have sharp, different costs:

| What the carrier must do | Least rank |
|---|---:|
| Generate \(M\) as compositum of its generic component fields | \(1+r\sum_{\ell^a\parallel m}\ell^a\) |
| Have \(M\) itself as one component | \(1+m^r\) |
| Have \(M\) as one component and, from it via each product of distinct designated Frobenii, forget exactly the corresponding inertia axes | \((m+1)^r\) |

The first minimum uses a **shared rational sink**. The last instead keeps every labeled partial quotient. Each attained minimum has a finite flat \(\Lambda\)-model, not just an abstract permutation realization.

## 1. The common sink is both allowed and forced

In [Borger–de Smit, Theorems 1.1–1.2](https://arxiv.org/abs/1809.02295), a finite Galois set with commuting prime operators admits an integral \(\Lambda\)-model exactly when, locally at each prime, the stable image of that operator is inertia-trivial and the operator on the stable image agrees with unramified Frobenius. One may use the proof of the global theorem to check the local criteria at all primes. Thus for any finite collection of subfields of \(M\), use their disjoint generic orbits and one shared \(K\)-point: at a prime ramifying in a component, the operator sends that whole component to the shared point; otherwise it acts by its Frobenius in that unramified component. The operators commute, because translations on each unramified orbit commute, and collapsing an orbit to the common fixed point commutes with any operation preserving that orbit or also collapsing it. Stable images are precisely the unramified components together with the sink at each prime, with the required actions. The criterion gives a finite flat integral model. Its generic points are conductor-periodic in the sense of the ray class monoid, not necessarily fixed by a power of every individual prime operator on the whole set.

The integral sink order is explicit, without needing the existence direction of the criterion. Write the component fields as \(M_j\), and let \(\mathfrak c_j\) be the product of the primes ramifying in \(M_j\). In \(\mathcal O_K\times\prod_j\mathcal O_{M_j}\) take the order of tuples \((a,x_j)\) with \(x_j-a\in\mathfrak c_j\mathcal O_{M_j}\). It is finite flat: as a module it is the diagonal \(\mathcal O_K\) plus the indicated ideals. The stated generic operators preserve it. Localize at a prime \(\mathfrak p\) of norm \(q\); the ramified components have \(x_j=a+\pi y_j\), where \(\pi\) generates \(\mathfrak p\) locally. Then \(x_j^q-a^q\in\pi^2\mathcal O_{M_j,\mathfrak p}\) by the binomial expansion, whereas the operator sends \(x_j\) to \(a\). Since \(a^q-a\in\pi\mathcal O_{K,\mathfrak p}\), the full difference is in \(\pi\) times the order, not merely componentwise divisible by \(\pi\). An unramified component is unconstrained there and has its usual Frobenius congruence. Thus the integral sink has the exact required congruence in every chart.

Conversely on any nonempty finite carrier, take the image of the product of sufficiently high powers of all designated prime operators. By commutativity it is contained in the stable image for every designated prime. Hence each inertia axis fixes every point in that image; their span is \(G\). There must be a rational point. This already proves the second cost and adds one point to the faithful permutation cost in the first.

## 2. The exact faithful permutation cost

For a nontrivial orbit \(G/H\), let \(D_H\subset G^\vee\) be the subgroup of characters trivial on \(H\). Its size is the orbit size. Faithfulness of the action on a family of orbits is exactly the condition that their \(D_H\)'s generate \(G^\vee\). Under the primary decomposition, for each \(\ell^a\parallel m\) let \(k_{\ell,H}\) be the dimension of the image of \(D_H\) in the mod-\(\ell\) reduction of the \((\mathbb Z/\ell^a)^r\) dual block. Lifts of \(k_{\ell,H}\) independent vectors generate at least \(\ell^{a k_{\ell,H}}\) elements, since an invertible minor mod \(\ell\) remains invertible over the prime-power ring. Thus
\[
 |D_H|\ge\prod_\ell \ell^{a k_{\ell,H}}
       \ge\sum_\ell k_{\ell,H}\ell^a
\]
(the product of at least two integers \(\ge2\) dominates their sum, counting the repeated factors; empty contribution is zero). Faithfulness implies \(\sum_H k_{\ell,H}\ge r\) for every \(\ell\). Summing gives the lower bound. It is attained by the \(r\) coordinate characters at each prime-power factor, as separate cyclic orbits, with the one shared rational sink from §1. Their component fields generate exactly \(M\).

## 3. Exact partial quotients cost a tensor-sized carrier

Let \(\mathfrak p_T=\prod_{i\in T}\mathfrak p_i\). In the third task, the image of a point of the faithful orbit under the operator for \(\mathfrak p_T\) must have stabilizer exactly \(\sum_{i\in T} I_i\), where \(I_i\) is its inertia axis. All those stabilizers are distinct. The image points therefore lie in different generic orbits for different subsets, and for \(T\) that orbit has size \(m^{r-|T|}\). Summing proves \((m+1)^r\) is necessary.

It is attained by the product of the \(r\) two-orbit carriers \(C_m\sqcup\{*\}\) of the coordinate fields from §1. The \(i\)-th ramified prime kills exactly the \(i\)-th coordinate and acts invertibly on every other one. Products preserve the integral Frobenius congruences and finite flatness; the orbit with precisely \(T\) collapsed has exactly the desired stabilizer. This supplies an integral Boolean family of partial comparisons, while pinpointing the price of demanding all of them from one carrier.

For example \(m=6,r=2\) the three minima are \(11,37,49\). All are attainable for the same split-place packet. The distinction is between generating a field by several coordinates, packaging it in one point, and retaining each exact intermediate inertia quotient.