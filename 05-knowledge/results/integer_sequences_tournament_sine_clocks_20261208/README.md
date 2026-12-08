# Integer sequences, sine clocks, and exact tournament reconstruction

This merges the [prime-role atlas](https://github.com/eliottcassidy2000/math/blob/9590a4da45a032f621b2f34e1d31bbb04951929d/05-knowledge/results/prime_roles_tournament_symmetry_atlas_20261208/README.md), [early spectral transfer work](https://github.com/eliottcassidy2000/math/commit/29352803fd6148320fa97830c41fbb5348e68d76), [even/odd metagraph forms](https://github.com/eliottcassidy2000/math/blob/9e15d2f8da5dd28e995f54e57b0b668a5c4a1de2/05-knowledge/results/metagraph_walsh_sheet_forms_20261208/README.md), and [Dirichlet character relay](https://github.com/eliottcassidy2000/math/blob/7dc20d5fbbe9a92299a716bdd320ca3f3aec85e6/05-knowledge/results/dirichlet_grh_tournament_character_relay_20261208/README.md). The Fourier rigidity step is a specialization of the classical prime-circulant cyclotomic argument, not a novelty claim for that theorem; compare [circulant digraphs determined by their spectra](https://www.sciencedirect.com/science/article/pii/S0012365X01001984).

## A tournament is an integer sign sequence on an odd clock

On \(\mathbf Z/n\mathbf Z\) with \(n=2m+1\), for each of the pairs of steps \(\{k,-k\}\), choose one direction \(a_k\in\{1,-1\}\). This gives exactly one unweighted circulant tournament with that marked address. Let \(P\) be cyclic translation and use skew adjacency:
\[
S=\sum_{k=1}^{m}a_k(P^k-P^{-k}),\qquad
S\chi_j=i b_j\chi_j,\quad b_j=2\sum_{k=1}^{m}a_k\sin(2\pi jk/n).
\]
Conversing negates the sequence and the signed frequencies. With frequency labels retained,
\[
a_k=\frac2n\sum_{j=1}^{m} b_j\sin(2\pi jk/n),\qquad
\sum_{j=1}^{m} b_j^2=n\sum_{k=1}^{m}a_k^2.
\]
These follow by finite sine orthogonality; no asymptotics are involved. The sine transform is natural because the comparison \(x\) versus \(y\) reverses under \(y\) versus \(x\): this is the odd sector of the cyclic address space.

Arbitrary signed integral coefficient words can also be encoded with no weighted tournament edges. Choose \(B\ge\max|a_k|\) and make each address a block of \(2B+1\) vertices (use any odd regular tournament inside). For each k use a circulant comparison between the two blocks with \(B+a_k\) forward offsets and the complementary backward offsets. Every row sees the same number of each, so block-constant functions form an exact invariant subspace. The induced skew coefficient is \(2a_k-1\). Subtract the fixed a=0 reference block read and divide by two; the entire integer sine word is recovered. The odd block size causes the offset, so it must be removed rather than silently omitted.

## Recover the prime circulant from a trace sequence; composite band blindness

The integer trace sequence counts closed walks with a minus sign for each reverse-arrow step:
\[
(-1)^r\operatorname{tr}(S^{2r})/2=\sum_{j=1}^{m}b_j^{2r}.
\]
The first m such counts determine the unordered \(b_j^2\) via Newton's identities. At prime order p they determine the tournament **among circulants**, up to a multiplier of addresses. Indeed equal spectra pair the value at the primitive frequency 1 of one circulant with some primitive frequency of the other. It cannot pair with the zero frequency: a rational polynomial of degree at most p−1 with constant coefficient zero cannot vanish at a primitive p-th root unless all its coefficients vanish. After relabeling by the matching nonzero multiplier, apply the same observation to the difference of the two step polynomials; the only relation of that degree is a multiple of \(1+z+\cdots+z^{p-1}\), and its constant term forces the multiple to be zero. This does not certify uniqueness among all tournament realizations of the spectrum.

In Paley11 the quadratic-residue steps are 1,3,4,5,9. Its skew matrix satisfies \(S^2=J-11I\) and the signed trace sequence is \(10(-11)^r\) at powers \(2r>0\): a one-term exponential recurrence, forced by a flat nonzero frequency magnitude. More generally Cauchy's inequality gives the flat lower bound \(n^2(n-1)\) for the fourth trace of any circulant tournament, with equality exactly when every nonzero-frequency magnitude is equal.

At composite order 49 there is an explicit blind band. Use residue mod 7 to specify a block; inside every block use Paley7 steps in the quotient by 7. Interblock directions depend only on the step mod 7. Use Paley steps {1,2,4} for the outer comparison in one board and carousel steps {1,2,3} in the other. At any unit frequency j mod 49, the sum over possible interblock lifts includes \(1+\zeta_{49}^{7j}+\cdots+\zeta_{49}^{42j}=0\). Thus the two boards agree at **every primitive frequency**. Their fourth traces are 707952 and 1783600, so they are not isomorphic and do not have the same full spectrum. Reading only unit frequencies would lose the entire outer comparison, not just an overall sign.

## Other recurrences require a marked interface

For any integer matrix A split \(A=A_+-A_-\) into entrywise nonnegative parts, and use two sheets with transition matrix
\[
L=\begin{pmatrix}A_+&A_-\\A_-&A_+\end{pmatrix}.
\]
It acts by \(A\) on antisymmetric vectors. Thus every rational generating function with an integral finite recurrence (after the needed initial state is gated) has a signed marked-walk realization; use the companion matrix. In a tournament, realize each single-step transition with the input/output projection relay and compose declared addresses. The even sector counts all paths, the odd sector measures their difference. Fibonacci needs no subtraction; an alternating or signed recurrence needs the second sheet. This is not a claim that every recurrence is the ordinary Hamiltonian count sequence of some family.

The GRH comparison uses a different character group, the multiplicative residue units. The exact part that transfers is how to preserve a named character and its signed weights. The fact that a cyclic word has an exact sine transform does not force cancellation of actual prime weights.

Run `node replay.js` for inverse sine checks, the Paley11 recurrence, the marked degree-49 aliasing, and a literal unweighted integral-coefficient lift.
