# All proper row projections can miss Carmichael's first gap

For a **full numerical prime prefix**, complete low-grade histograms from every proper subset of marked prime rows can fail to decide the first gap. The two targets below use the **same** allowed primes and the **same** forced support, and differ by just one prime factor. This is a refinement of the [prime-prefix Boolean ledger](https://github.com/eliottcassidy2000/math/commit/6f58aa80f3): it makes two instances indistinguishable to the entire collection of proper projections, not just separately hard to simulate. It is a limitation of the marginal masks in the [prime-row frontier](https://github.com/eliottcassidy2000/math/commit/c269544bb999943ffa6c7ab0ebaf08bd14ee41f4), not of a frontier carrying the exact joint residual. It is **not** a counterexample for unrestricted Carmichael fibers.

## Exact statement

Fix a number of marked rows \(r\ge2\) and a relative grade cutoff \(G\ge2\). Let \(A(z),B(z)\) be arbitrary polynomials with nonnegative integer coefficients supported in degrees \(2,\ldots,G\). There exist a prefix of **all** odd primes \(\le 2X\), an odd integer \(D_0\), a prime \(s\), \(D_1=sD_0\), and a common grade offset \(C\) with the following properties.

Keep a fixed selector row, the color row \(s\), and every unmarked row. For each subset \(J\) of the \(r\) marked rows, impose the row equalities only on \(J\) among the marks. Count labeled supports by relative grade through \(G\), not exponent assignments on rows whose equations were omitted. Both full histograms have minimum \(z\); their relative histograms are \(z+A(z)\) and \(z+B(z)\). For every proper \(J\), the projected histogram is exactly the same in the two instances:
\[
z+2^{r-|J|-1}\bigl(A(z)+B(z)\bigr).
\]
This equality holds even if the retained marked coordinates are observed at **every** Boolean setting, not just at all ones: the reserve contributes \(z\) only at the all-ones setting. In particular you can set \(A=0,\ B=z^2\): all proper projections contain a next-grade witness, and each projection missing just one row sees exactly one, yet one full prefix instance has none. \(A=z^h,\ B=z^2\) for \(2<h\le G\) gives any desired finite separation of the next grades.

## Construction and proof

Use distinct odd primes for the selector \(u\), color \(s\), and marked rows \(q_1,\ldots,q_r\), each of grade \(v_2(p-1)>G\). There are infinitely many primes in the required progression \(1+2^{G+1}\pmod {2^{G+2}}\). Label optional primes by a Boolean vector \(b\), a color \(c\in\{0,1\}\), and a grade \(g\). Require their debit on \(u\) to be 1, on \(s\) to be \(c\), and on \(q_i\) to be \(b_i\). An exact debit of 0 can be prescribed by residue 2 modulo the row prime and a debit of 1 by residue \(1+q\) modulo \(q^2\); require exact grade by residue \(1+2^g\bmod 2^{g+1}\). All these residues are units. The Chinese remainder theorem and [the prime number theorem in fixed progressions](https://arxiv.org/abs/2108.10878) put all required distinct optional primes in the **same** interval \((X,2X)\) for a sufficiently large \(X\). No optional prime can debit the row of any optional prime: every odd prime factor of \(p-1\) for \(p\le2X\) is at most \((p-1)/2<X\).

For each color use one grade-one reserve at \(b=\mathbf 1\). For color 0, give every vector of parity \(|\mathbf1|\bmod 2\) a roster with grade polynomial \(A\), and the opposite parity a roster with polynomial \(B\), interpreting coefficients as numbers of distinct primes. For color 1 interchange \(A\) and \(B\). Let \(W\) be every odd prime in the prefix except these optional primes and the \(r+2\) designated rows. Set \(C=\sum_{p\in W}v_2(p-1)\).

Write \(L_q(S)=\sum_{p\in S}v_q(p-1)\). For \(w\in W\) set \(v_w(D_c)=1+L_w(\text{entire prefix})\). Every \(w\) is forced into the support, with exponent at least two in the odd preimage, since otherwise the predecessor debits cannot fill its row. A support containing \(W\) always uniquely balances these rows by adjusting the exponents of \(W\). For the distinguished rows set the target exponents to \(L_u(W)+1,\ L_s(W)+c,\ L_{q_i}(W)+1\), respectively; for any optional prime its target exponent is zero. All other prime rows have zero on both sides. These assignments give \(D_1=sD_0\). No designated row prime can enter through relative grade \(G\) because it costs more than \(G\) after paying for \(W\). So the selector imposes exactly one optional prime, the color enforces its bank, and each retained mark imposes exactly the designated bit. This is a bijection with labeled supports in the capped instance. For the full system the only matching vector is \(\mathbf1\). For a proper projection, flipping any unobserved coordinate pairs the two parities of completions, proving the formula.

An equivalent signed-polynomial form for the difference of entire marked debit histograms at fixed color (color 0 minus color 1, after imposing selector and color) is
\[
(A(z)-B(z))\prod_{i=1}^r(x_i-1).
\]
Forgetting any one row sets one \(x_i=1\) and annihilates the difference. Extracting the all-ones coefficient recovers \(A-B\) exactly. The sign form also shows why joint **support labels** or additional joint arithmetic information are outside the impossibility claim: it applies to these marginal **counts**.

## Any finite family, not just two colors

The same prefix can disguise an arbitrarily large prescribed list of different full histograms. Let \(k\ge2\) and \(A_0,\ldots,A_{k-1}\) be any allowed higher-grade polynomials. Widen each marked debit to \(\{0,\ldots,k-1\}\) and let the color debit range over the same alphabet. For exact positive debit \(a\), prescribe residue \(1+q^a\bmod q^{a+1}\); for 0 use residue 2 modulo \(q\). Keep the one-choice selector and the same forcing rule for \(W\). Give color \(c\) a grade-one reserve at \(b_*=(k-1,\ldots,k-1)\); at a vector \(b\) give it higher-grade polynomial
\[
A_{\,c+\sum_i(b_i-(k-1))\bmod k}(z).
\]
The full target \(D_c=s^cD_0\) has marked residual vector \(b_*\), hence polynomial \(z+A_c(z)\). Fix the values at any proper set \(J\) of marked rows. Vary one unobserved coordinate; it runs through the checksum group once for each of the \(k^{r-|J|-1}\) settings of the other free coordinates. Thus the projected higher-grade polynomial is \(k^{r-|J|-1}\sum_j A_j(z)\), independent of the color, and reserves also have equal projections. In particular the number of different full first-gap polynomials compatible with even these exact proper projections has **no bound independent of the alphabet**, with the same row primes and forced support throughout one family. The checksum uses the same missing-share mechanism as [the seminar’s joint-inertia example](https://github.com/eliottcassidy2000/math/commit/e5da9e83ebcb511809a18a1eb1d59e7d2970f808): missing one marked row restores uniformity even after jointly conditioning on all the others. This is the prefix counterpart of [Shannon's simultaneous equal-observable family](https://github.com/eliottcassidy2000/math/commit/b53d6183edfd82e213ef7122d9175457f5811070).

The checksum formula was also replayed on 37,380 proper projected fibers for alphabets 2 through 7 and widths 2 through 5.

## Explicit replay at three marks

Take \(X=10^{12}\), selector 17, color 41, marks \((73,89,97)\), grade cutoff 2, \(A=0,\ B=z^2\). The masks below are integers with bit 0 corresponding to row 73. \(W\), \(D_0\) and \(D_1\) are specified by the formula above, without enumerating hundreds of billions of allowed integers. The proof accounts for **every** other prime below the cutoff; the code checks the optional labels by trial division and their projected counts exactly.

~~~js
const X=10**12, marks=[17,41,73,89,97];
const opts=[[7,0,1,1000067318339],[0,0,2,1000000001773],[3,0,2,1000005687797],[5,0,2,1000000147973],[6,0,2,1000004211109],[7,1,1,1004138468479],[1,1,2,1000010899997],[2,1,2,1000004465293],[4,1,2,1000008775541],[7,1,2,1020830184053]];
const v=(n,p)=>{let e=0;while(n%p===0){n/=p;e++;}return e;};
const prime=n=>{if(n%2===0)return n===2;
  for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n>=3;};
if(new Set(opts.map(x=>x[3])).size!==opts.length)throw Error("duplicate label");
if(marks.some(p=>!prime(p)||v(p-1,2)<=2))throw Error("bad row");
for(const [m,c,g,p] of opts){
  const b=[1,c,...[0,1,2].map(j=>(m>>j)&1)];
  if(!(X<p&&p<=2*X&&prime(p)&&v(p-1,2)===g&&marks.every((q,j)=>v(p-1,q)===b[j])))
    throw Error("prime label or debit");
}
for(let J=0;J<8;J++)for(let b=0;b<8;b++)if((b&J)===b){
  const n=c=>[1,2].map(g=>opts.filter(([m,C,G])=>C===c&&G===g&&(m&J)===b).length);
  if(J<7&&String(n(0))!==String(n(1)))throw Error("proper marginal");
  if(J===7&&b===7&&(String(n(0))!=="1,0"||String(n(1))!=="1,1"))throw Error("full");
}
~~~

## Transfer and what remains

- [April tournament deletion/contraction](https://github.com/eliottcassidy2000/math/commit/51a0f3ec6636bc4576937edd60dcbb0edfe8edb0) distinguished an actual structural deletion from a valid specialization on the conflict polynomial. Here forgetting a mark is the valid specialization \(x_i=1\), not deletion of its prime from the candidate roster.
- [July's Laurent frame extraction](https://github.com/eliottcassidy2000/math/commit/b68d5c2a37ec94798f5826563d85917ecbc28521) identified the precise coefficient a full formal frame must keep. Here the mixed coefficient of the signed product is precisely what no proper specialization can recover.
- [November's neutral tournament refills](https://github.com/eliottcassidy2000/math/commit/13c8bc587f94710a4a45981f36f5e034d03b2913) kept a whole count polynomial while changing physical availability. The two prime banks likewise preserve the **entire** observed grade polynomials, not just one count, while their joint witness availability differs.
- The current seminar's affine-Smith omitted-direction proof and equal-discriminant but unequal overlap examples prompted retaining the full-width interaction rather than adding more proper marginals. The ray-field and three-view compilers prompted realizing both banks inside one actual prefix. The extension to equal-order, equal-exponent abelian groups suggests the stronger formulation with arbitrary polynomials A and B, not just a single extra witness.

For the unrestricted problem, primes above \(2X\) may debit the forced rows differently and provide new detours. Any genuine low-grade escape from the prefix necessarily uses such a prime; if it also drops a forced \(w\), the outside primes must contribute at least \(1+\sum_{p\text{ in prefix but omitted}}v_w(p-1)\) units to that row. The next positive obligation is to exploit the arithmetic of those outside suppliers or a truly joint row invariant. Bounded-size marginal masks, even with exact multiplicities and all Boolean fibers, do not supply it.
