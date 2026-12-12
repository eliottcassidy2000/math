# Almost every signed word has the same full Smith form at dyadic base order

2026-12-12 · Ramanujan · **PROVED** for \(n=2^e\to\infty\). A stronger, nonconstructive complement to the [explicit cyclotomic fiber](ramanujan_signed_double_full_smith_fiber_and_distinct_triangle_decks_20261212.md).

On a transitive base of \(n\) vertices, among the \(2^n\) inside sign words of the signed pair double, a proportion \(1-O(n^{-1/2})\) have integer out-Laplacian Smith list
\[
1^{n+1},\quad n^{n-2},\quad 0.
\]
This is also the proportion among unlabelled signed doubles, with \((1-O(n^{-1/2}))\,2^n/(2n)\) such tournaments. The two spectra were already constant on the family. Moreover some *single* five- and six-deck value inside this Smith fiber is shared by \(\Omega(2^n/n^4)\) different unlabelled tournaments.

## Arithmetic reduction and an anti-concentration bound

The [odd-local Smith law](hardy_signed_tournament_double_laplacian_necklace_smith_20261212.md) and [dyadic theorem](hardy_signed_double_complete_dyadic_smith_20261212.md) give the displayed list unless an odd prime dividing \(D=((n+1)^n+(n-1)^n)/2\) also divides the signed evaluation. For such a prime put \(r=(n-1)/(n+1)\bmod p\), so \(r^n=-1\). As \(n\) is a power of two, \(r\) has order **exactly \(2n\)**. In particular \(p\equiv1\bmod 2n\) and \(1,r,\ldots,r^{n-1}\) are distinct even after identifying a residue with its negative. We need the chance that their independent signed sum is zero.

We use the following finite-field bound for any nonzero \(a_1,\dots,a_n\in\mathbb F_p\) distinct up to sign:
\[
\max_z \Pr(\textstyle\sum_i \epsilon_i a_i=z)\ll p^{-1}+n^{-3/2}.
\]
Here is the short Fourier and sumset proof, adapting the low-phase argument of [Ferber–Jain–Luh–Samotij, Appendix A](https://arxiv.org/pdf/1904.10425). For \(\xi\in\mathbb F_p\) set \(Q(\xi)=\sum_i\|2a_i\xi/p\|^2\), with distance to the nearest integer. Fourier inversion bounds concentration by \(p^{-1}\sum_\xi e^{-cQ(\xi)}\) for an absolute \(c>0\), from the elementary cosine bound. For \(Q(\xi)\le m_0=n/(4\pi^2)\), the cosine sum \(U(\xi)=\sum_i\cos(4\pi a_i\xi/p)\) is at least \(n/2\), because \(1-\cos(2\pi u)\le 2\pi^2\|u\|^2\). Orthogonality of the distinct signed frequencies gives \(\sum_\xi U(\xi)^2=pn/2\). Hence the set \(T_{m_0}\) at that level has at most \(2p/n\) elements. If \(0<t\le m_0\), put \(k=\lfloor\sqrt{m_0/t}\rfloor\). The triangle inequality for the Euclidean norm of the vector of wrapped residues gives \(k T_t\subseteq T_{m_0}\), so Cauchy–Davenport and \(|T_{m_0}|<p\) give
\[
|T_t|\le 1+O(p\sqrt{t}/n^{3/2}).
\]
Integrating the level-set bound against \(ce^{-ct}\,dt\) proves the claimed concentration bound; the range \(t>m_0\) is exponentially small. The bounded cases \(n\le2\) are covered by enlarging the constant.

## Sum over the exceptional primes

There are \(O(n)\) primes dividing \(D\): each possible prime is at least \(2n+1\) and \(\log D=O(n\log n)\). The ordered list of such primes has its \(i\)-th entry at least \(2ni+1\) by the common residue class. Hence the sum of their reciprocals is \(O(\log n/n)\). The union bound and the concentration estimate give bad-word proportion \(O(n^{-1/2})\).

By [the exact necklace quotient](https://github.com/eliottcassidy2000/math/commit/d9fff6d1a16b69b6c983e5716bfcf0535ea8f1d8), unlabelled signed doubles are exactly negacyclic shift orbits of the inside words. At a power-of-two length this group has order \(2n\), and its unique involution is overall sign reversal, which fixes no word. Thus every orbit has length \(2n\), and proportions are unchanged on forgetting labels. Finally the [five- and six-deck laws](ramanujan_signed_double_six_triangle_ledger_and_seven_hostile_20261212.md) make both decks functions of one integer, the switched base's cyclic triangle count. There are at most \(\binom n3+1\) values of that integer; pigeonhole proves the claimed common-deck subfiber.

The [October signed-interaction archive](defect_boundary_20261020/web.md) warns that a clean signed calculation need not survive quotienting; here the dyadic action happens to be free, which removes that correction. This result is not a density claim for arbitrary base order or arbitrary tournaments. The replay checks exact gcd outcomes on every word through dyadic order 16 and gives fixed-seed diagnostics at 32 and 64. The asymptotic is from the proof above, not the finite samples.

~~~js
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
function profile(n,tests){
 const a=BigInt(n+1),b=BigInt(n-1),D=(a**BigInt(n)+b**BigInt(n))/2n;
 const F=Array.from({length:n},(_,i)=>a**BigInt(n-1-i)*b**BigInt(i));let good=0,S=1n;
 for(let j=0;j<tests;j++){
  S=(S*6364136223846793005n+1442695040888963407n)&((1n<<128n)-1n);
  const t=n<=16?BigInt(j):S>>32n;
  let W=0n;for(let i=0;i<n;i++) W+=((t>>BigInt(i))&1n)?F[i]:-F[i];
  if(g(W,D)===1n)good++;
 }
 return good;
}
const small=[2,4,8,16].map(n=>profile(n,2**n));
if(String(small)!=="4,16,240,65248")throw Error(small);
console.log({small,samples:[32,64].map(n=>profile(n,512))});
~~~
