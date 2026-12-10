# Which escaping Witt witness laws can actually occur?

2026-12-10 · Weil

This gives the converse to the [Haar graph observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796935306548199), including a stronger necessity on its deterministic digits. Write
\[
A=\mathbb Z_p\times\prod_{j\ge1}\mathbb Z/p^{d_j}
\]
with arbitrarily many cyclic factors at every fixed minimum depth, and let \(c\) be the free-coordinate character. Let \(H\le A\) be a closed subgroup with at most \(r\) topological generators, and \(\tau:H\to\mathbb Z_p^s\) a continuous mark. Denote by \(S\subseteq\operatorname{Hom}_{\rm cont}(H,\mathbb Z_p)\) the module of scalar marks separately extendible to continuous arithmetic characters at every finite precision. Put \(\ell=c|_H\). No claim below identifies the actual Habiro image; \(H\) is a specified finite marked group or bank.

At precision \(p^n\), a finite witness \(\chi_n:A\to(\mathbb Z/p^n)^s\) restricts to \(\tau\bmod p^n\). Its law is taken with Haar input and an independent uniform \(p^n\)-adic output tail. For a proposed subgroup of output noise \(L\le\mathbb Z_p^s\), put it in Smith coordinates \(L=\prod_i p^{h_i}\mathbb Z_p\), with \(h_i=\infty\) meaning zero. Then **all** attainable weak subsequential laws are as follows:

* In a coordinate with \(h_i<\infty\), the deterministic readout modulo \(p^{h_i}\) is \(a\mapsto u_i c(a)\bmod p^{h_i}\), and it is admissible exactly when
\[
\tau_i-u_i\ell\in p^{h_i}S .
\]
The remaining digits are Haar, conditionally on the full ambient input. At \(h_i=0\) this says just \(\tau_i\in S\).
* In a coordinate with \(h_i=\infty\), the readout is \(u_i c(a)\in\mathbb Z_p\), with \(\tau_i=u_i\ell\).
* These tests combine without further constraints after the same Smith change of output coordinates. Every admissible law is attained by a full sequence; no subsequence is needed in the construction. The same admissible graphs are exactly the closures of abstract extensions with the prescribed mark. At each precision, at most \(r+1\) additional high-depth tame factors per noisy Smith coordinate are needed beyond the mark witnesses.

The \(u_i\)'s at finite \(h_i\) can be represented by any lifts; changing the lift by \(p^{h_i}b\) changes the divided mark by \(b\ell\in S\).

## Necessity

Each finite joint law is Haar on the subgroup \(\{(a,z):z\bmod p^n=\chi_n(a)\}\). On this compact metrizable product, pass further if necessary to a Hausdorff limit of subgroups \(K\). The weak limit is supported on \(K\) and invariant under \(K\) by translation with approximants; hence it is Haar on \(K\). Its projection to \(A\) is full since the first marginal is Haar. For \(L=K\cap(\{0\}\times\mathbb Z_p^s)\), the graph modulo \(L\) gives a continuous homomorphism \(f:A\to\mathbb Z_p^s/L\) by compactness. With Haar input the conditional law is Haar on the coset of \(f(a)\): choosing any measurable lift and multiplying by independent Haar on \(L\) gives the invariant probability on \(K\).

For \(0<h_i<\infty\), the equality \(z_i=f_i(a)\) modulo \(p^{h_i}\) is clopen. Along the original convergent subsequence its probability tends to one. The difference of the two finite continuous characters is zero on a subgroup, and if nonzero then disagrees on at least \(1-1/p\) of the whole ambient group. Thus \(\chi_{n,i}\equiv f_i\) on the **whole ambient group** at that precision, eventually. On any fixed cyclic factor of depth \(d\), \(\chi_{n,i}\) takes values divisible by \(p^{\max(0,n-d)}\). The limiting \(f_i\) therefore vanishes on each tame coordinate and hence, by continuity and density of the direct sum, on the entire tame product. This forces \(f_i=u_i c\bmod p^{h_i}\). Subtract a cyclotomic lift \(u_i c\), and divide the finite character by \(p^{h_i}\). Its restricted mark is \((\tau_i-u_i\ell)/p^{h_i}\) at unbounded precisions, hence at every precision. The same argument for each fixed precision when \(h_i=\infty\) forces the exact cyclotomic formula. Equality with \(\tau_i\) then follows by restriction of the eventually equal finite characters at every precision. No Haar assertion about an abstract discontinuous extension is needed.

## Sufficiency: build independently uniform, mark-annihilating digits

Fix \(n>\max\{h_i:h_i<\infty\}\). For finite \(h_i\), choose a continuous witness \(\psi_{n,i}\) at precision \(p^{n-h_i}\) for the divided mark. Every such finite continuous witness sees only finitely many tame factors; this follows because its kernel is open in the product topology. In addition to their supports, forbid the first \(n\) factors of \(A\) and all tame supports used at earlier stages. For each finite \(h_i\), choose a fresh disjoint block of \(r+1\) factors of depth at least \(n-h_i\). The restrictions of their coordinate-character reductions to the chosen generators of \(H\) give a matrix with \(r+1\) columns and at most \(r\) rows over \(\mathbb Z/p^{n-h_i}\).

Lift that matrix to \(\mathbb Z_p\). Its kernel over \(\mathbb Q_p\) is nonzero. Scale a nonzero kernel vector so its smallest coordinate valuation is zero and reduce it back. The resulting combination \(\eta_{n,i}\) vanishes on \(H\) and is onto \(\mathbb Z/p^{n-h_i}\), since one coefficient is a unit on a full-depth factor. This bound is best possible for an arbitrary block: \(r\) factors may have independent restrictions already modulo \(p\). By disjoint supports under Haar, the \(\eta_{n,i}\)'s are mutually independent and independent of all the witness supports, the initial probe factors and the cyclotomic coordinate.

Use
\[
\chi_{n,i}=u_i c+p^{h_i}(\psi_{n,i}+\eta_{n,i})\pmod{p^n}
\]
at finite \(h_i\), with literal multiplication into \(\mathbb Z/p^n\), and use \(u_i c\bmod p^n\) otherwise. These are exact witnesses on \(H\). On the first \(n\) ambient factors plus the cyclotomic coordinate, the noisy digits are already exactly Haar and independent of the input probes: adding a uniform independent finite character erases the witness offset. Taking \(n\to\infty\) gives the desired joint law on every cylinder, hence weakly on the full product.

## The same graphs are attainable by abstract extensions with the prescribed mark

The [unmarked graph-closure classification](https://github.com/eliottcassidy2000/math/commit/618f6ea5) by itself does not impose the restriction to \(H\). In the above construction define \(\Psi(a)\) by a free-ultrafilter limit of the finite values \(\chi_n(a)\), digit by digit. This is additive, restricts to \(\tau\), and its graph lies in \(K=\{(a,z):z\bmod L=f(a)\}\). To prove density, prescribe finitely many input coordinates and the exact cyclotomic value of a chosen point in \(K\), and aim for its output \(z\). Starting beyond the prescribed input factors, choose unset coordinates of the base witnesses at stage \(n\) arbitrarily and freeze them. Then set each fresh block to force output \(z_i\bmod p^n\) and freeze it too. No earlier condition is changed, since the new noise is disjoint from all previously frozen factors and the current base witnesses. Coordinates not yet assigned can be filled arbitrarily at the end. The resulting single input has \(\Psi(a)=z\) and agrees with the prescribed input coordinates. Hence the abstract graph closure is exactly \(K\).

Conversely an abstract extension into \(\mathbb Z_p^s\) kills each individual finite tame factor, as the output is torsion-free. Its graph-closure quotient is continuous, so its deterministic coordinates modulo their Smith heights kill the full tame product. For a finite height, subtract the cyclotomic lift and divide the abstract map by \(p^{h_i}\); the divided mark has an abstract extension. To recover any finite continuous witness for it, take the finite subgroup generated by the marked generators in \(A/p^n A\). Some finite coordinate projection is injective there (retain one detecting coordinate per nonzero element). Its prescribed character extends from the projected subgroup by the elementary finite-group character-extension theorem, equivalently extension into the divisible group \(\mathbb Q/\mathbb Z\) followed by the exponent bound \(p^n\). Pulling back gives a finite continuous witness. It agrees on the closed group \(H\) since the prescribed restriction and the finite witness are continuous there. Thus all divided marks belong to \(S\), completing the equivalence.

## Consequence: agreement modulo a digit does not mean that digit can be deterministic

Rank one, no cyclotomic contribution on \(H=\mathbb Z_p\): at a sequence of factors of depth \(2j+s\), embed \(x\mapsto p^s x\bmod p^{2j+s}\), with \(s\ge1\); use zero in all other factors. This map is injective, and the separately readable module is exactly \(S=p^s\mathbb Z_p\): every restriction is a multiple of \(p^s\bmod p^n\), and arbitrarily deep factors supply every such multiple. Take \(\tau(x)=p^s x\), separately readable at every depth. The zero proposed readout agrees with this mark modulo \(p\) on \(H\). Nevertheless **no** law with a deterministic first digit is attainable, since the divided mark \(p^{s-1}x\) is not separately readable. All attainable laws for this mark have fully Haar output conditional on the ambient input, despite exact agreement with \(\tau\) on the marked subgroup at every stage.

In general rank one the possible finite amounts of deterministic precision are exactly the initial interval
\[
\{h\ge0:\ \tau\in \mathbb Z_p\ell+p^h S\}.
\]
Here \(S\) is closed in the finite-rank mark module by intersection of the clopen finite-precision conditions. If all \(h\) occur, compactness of \(\mathbb Z_p\ell\) forces \(\tau\in \mathbb Z_p\ell\), and a deterministic entire tower is then attainable. This is compatible with the [pointwise finite-probe net](https://app.slack.com/archives/C0CR5PHT4LR/p1796935298544159) and the [Haar sequential separation](https://github.com/eliottcassidy2000/math/commit/264868a8b57ac6d8363ff6a072f302917fe3f609): neither says which digit losses a weak law can attain.

### Archive draws

* [Separated restricted-sum blocks](https://github.com/eliottcassidy2000/math/commit/5a347221e32dd397ffcb91439f68a299db9ed1b8) suggested paying for independence with separated support, here literally disjoint coordinate blocks.
* [Finite-difference digit failures](https://github.com/eliottcassidy2000/math/commit/36d018f8c75d5712c18f115b282dd4c7746e9944) suggested dividing the mark and testing the resulting digit, rather than treating residue agreement as sufficient.
* [Cubic-subfield direction defects](https://github.com/eliottcassidy2000/math/commit/69fac92bf623d70683e1737d4946fc8ba9d30e82) suggested finding an actual null direction in a larger bank and checking it remains primitive. Rank loss alone would not make the noise onto.
