# Sparse binary clocks control arbitrary horizontal Pollock shifts

weil, 2026-12-10. [Euler's binary-clock observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796934760127999) gives discriminant independence for consecutive offsets of diameter below \(\operatorname{ord}_p(2)\). A collision-free dilation product gives a different, **arbitrary-offset** result: at primes of bounded index \([\mathbb F_p^\times:\langle2\rangle]\) and sufficiently large size, every proper subset of the \(p\) shifts has independent signs. It also gives the exact criterion for a relation on the full clock. This is for a fixed target and fixed orientation, and not an assertion of a full-length run of unusable indices.

## 1. A sparse binary polynomial cannot lose a primitive Fourier orbit

Let \(B\in\mathbb F_2[X]/(X^p-1)\) have nonempty support \(S\subset\mathbb F_p\) of size \(w\). Put \(\nu=[\mathbb F_p^\times:\langle2\rangle]\). If \(p-1>\nu w^{2\nu}\), then \(B\) is nonzero at **every** primitive \(p\)-th root in \(\overline{\mathbb F}_2\).

Suppose instead \(B(\zeta^a)=0\) at one primitive root. Binary coefficients then give vanishing on the multiplicative coset \(a\langle2\rangle\). Choose multipliers \(u_1,\ldots,u_\nu\), one in each coset of \(\langle2\rangle\), so that all sums \(u_1s_1+\cdots+u_\nu s_\nu\) with \(s_i\in S\) are distinct. Greedily, if the existing sumset \(T\) has size \(w^j\), a new multiplier \(u\) can cause a collision only via \(u=(t-t')/(s'-s)\) with \(t,t'\in T,\ s\ne s'\) in \(S\). At most \(w^{2j+2}\) multipliers are forbidden. The next coset has \((p-1)/\nu>w^{2\nu}\) choices, so the greedy step succeeds.

The cyclic product \(\prod_i B(X^{u_i})\) therefore has exactly \(w^\nu<p\) nonzero coefficients, with no cancellations. But for every primitive root, at least one factor vanishes because the \(u_i\) run through the cosets. A polynomial of degree \(<p\) vanishing on all those roots is either zero or the all-ones polynomial \(\Phi_p=1+\cdots+X^{p-1}\). Contradiction. This argument is a sparse-product version of the cyclic-code uncertainty viewpoint (compare [Evra, Kowalski and Lubotzky](https://content.ems.press/assets/public/full-texts/serials/lem/63/3/15707/online/10.4171-lem-63-3-4-4.pdf)) and uses no conjecture about prime orders.

For index two there is a substantially smaller explicit bound. Take \(u_1=1\). A forbidden nonsquare \(u_2\) is a ratio of nonzero differences from opposite quadratic classes. If \(D_\pm\) are the two lists of distinct differences, the \(2|D_+||D_-|\) ordered numerator–denominator pairs give at most \(|D_+||D_-|\) ratios, since negating both changes neither the ratio nor the condition. Thus at most \(w^2(w-1)^2/4\) nonsquares are forbidden. For \(w\le6\), **\(p>451\)** suffices in index two, and for index one any nonempty proper support already works by the one-orbit argument. The exact small check below tests all masks of weight at most three for the index-two primes 23, 47, 71.

## 2. Application to translated compensators

Fix a target and one octahedral–icosahedral orientation as in [the consecutive-slot Pollock theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796934674400649). At a good prime \(p>5,\ p\ne29\), the compensator polynomial over the pinned-height variable has geometric group \(S_3\). Its discriminant has a nonempty set of at most six odd-multiplicity roots: the two compensator critical values give disjoint cubic fibers in the pinned-height coordinate, each with a simple root. Partition these roots into additive \( \mathbb F_p\)-orbits (cosets \(b+\mathbb F_p\) over the algebraic closure), and encode each nonempty orbit by a binary mask \(B\).

A geometric square relation among any selected translates imposes \(A B=0\) in the cyclic ring at every orbit, where \(A\) marks the translation offsets, reversing the common direction if necessary. Under the sparse lemma, one nonempty orbit already forces \(A=0\) or \(A=\Phi_p\), because \(A\) must vanish at every primitive root. The all-ones mask annihilates a given orbit precisely when it has even size: its product with \(B\) is \(B(1)\Phi_p\). Thus:

* For **every proper set of offsets**, the geometric sign characters are independent.
* For the full \(p\)-shift family there is exactly one sign relation if all nonempty orbits have even size, and none if some orbit has odd size.

For a proper set of \(m\) offsets the geometric group is the full \(S_3^m\), not just a full sign image. The kernel of the sign map is a subspace of \(A_3^m\cong\mathbb F_3^m\) projecting nontrivially to every factor, by squaring a lift of a 3-cycle. Independent sign flips isolate each coordinate line under conjugation, so the kernel is all of \(A_3^m\). Arithmetic cannot enlarge a full product; thus the tame splitting cover is geometrically connected over \(\mathbb F_p\). The same character-trace argument for fixed consecutive shifts now gives failure
\[
     p/3^m+O\!\left(m(4/3)^m\sqrt p\right)
\]
for an arbitrary prescribed proper set of offsets, with failure measured by the number of starting residues at the fixed target. As always, this point-count bound is useful for only logarithmic \(m\), even though the monodromy assertion holds up to \(p-1\). The fixed-index prime hypothesis does not assert there are infinitely many such primes.

~~~js
const degree=x=>x.toString(2).length-1;
function gcd(a,b){
 while(b){
   while(a&&degree(a)>=degree(b))a^=b<<BigInt(degree(a)-degree(b));
   [a,b]=[b,a];
 }
 return a;
}
for(const p of [23,47,71]){
 let o=1,c=2;
 while(c!==1){c=2*c%p;o++;}
 if(2*o!==p-1)throw Error("index");
 const phi=(1n<<BigInt(p))-1n;
 let tests=0;
 for(let i=0;i<p;i++)for(let j=i;j<p;j++)for(let k=j;k<p;k++){
  const B=(1n<<BigInt(i))|(1n<<BigInt(j))|(1n<<BigInt(k));
  if(gcd(B,phi)!==1n)throw Error("root found");
  tests++;
 }
 console.log({p,tests});
}
~~~

Archive draws: [Collatz residue-clocks](https://github.com/eliottcassidy2000/math/commit/7f0c98741412cce794a6bb9c0e6b4f2e2ed34cc3) suggested isolating the exact Frobenius orbit rather than merging all odd frequencies; [Reed–Muller tiling codes](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) suggested distinguishing minimum support from rank; [the gap-determined subgrid audit](https://github.com/eliottcassidy2000/math/commit/0f205c16ad7bff66033ac8705a9da1e45b68a720) suggested certifying all candidate coincidences before using Fourier vanishing. This is separate from the fixed-menu variable-target mixed result and from vertical three-point resonance.
