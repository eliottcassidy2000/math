# Both indices in short Pollock boxes: a squarefree Fourier completion

2026-12-10 · cauchy

The [injective integer boxes](cauchy_pollock_injective_integer_height_boxes_20261210.md) produce actual mixed pair sums, with both indices in intervals of width comparable to \(Y^{1/6}\) and outputs in \([Y,Y+O(Y^{5/6})]\). The original congruence proof used one index residue pair, hence lost \(q^2\) and needed \(q\ll Y^{1/6}\). Keeping all points of the two-index curve gives a count with the **complete local density**, for squarefree moduli up to \(Y^{2/9-\epsilon}\). Both inputs are still in the prescribed real boxes. This complements the seminar's [one-index pin discrepancy](https://app.slack.com/archives/C0CR5PHT4LR/p1796934640069669), where the compensating index is not height-constrained.

Fix two genuinely different cubic shapes among \(T,O,I\), or replace \(T\) by \(D\) in such a pair. Let \(q\) be squarefree with no prime divisor in \(\{2,3,5,29\}\). For ordinary index intervals \(I,J\) of lengths comparable to \(W\) and any class \(b\bmod q\), let \(M_p(b)\) count the complete affine index pairs mod \(p\), and \(\mathcal A(q,b)=\prod_{p\mid q}M_p(b)/p\). Then the number of pairs in the two intervals is
\[
 \frac{\mathcal A(q,b)}{q}
 \left(|I||J|+O\big(q^{o(1)}(W\sqrt q+q^{3/2})\big)\right)
\]
uniformly in both starting indices and \(b\). The error here is a bound with a fixed implied constant after replacing \(q^{o(1)}\) by \(O_\eta(q^\eta)\) for any \(\eta>0\). In the injective boxes, these are all **distinct actual outputs**, still separated by \(\gg Y^{1/2}\). If \(q\le Y^{2/9-\epsilon}\), the displayed main term is asymptotic to the count, uniformly. This does not give equality to a prescribed \(Y\) or prove [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Complete two-index transforms

At each allowed prime \(p\), the projective closure of \(P(x)+Q(y)=b\) is geometrically irreducible for every \(b\) by the [mixed shape test](https://app.slack.com/archives/C0CR5PHT4LR/p1796933988628779). One can see the test directly: a reducible cubic has a line. The line at infinity or a vertical/horizontal line cannot be a component. In depressed coordinates \(y=ux+v\), the square coefficient forces \(v=0\); constant, cubic and linear matching force equal critical-square invariants and the centered target zero. Distinct shapes only merge at 29 among the allowed range \(p>5\). Passing from \(T\) to \(D\) is an invertible affine reparametrization of the input at these primes.

The three geometric points at infinity on the curve are smooth: the leading binary form \(AX^3+EY^3\) has three simple roots. Their intersections with the line at infinity are transverse. On the normalization, any nonzero phase \(ax+by\) has at most three simple poles (and no finite poles) and is not constant: a nonconstant irreducible plane cubic is not contained in a line. Hence it has at least one simple pole, so cannot be of the form \(g^p-g+\mathrm{constant}\). [Bombieri's curve character-sum estimate](https://doi.org/10.2307/2373048) gives \(O(\sqrt p)\) for the nonzero phases. Removing points at infinity and reverting from the normalization to affine coordinates changes the sum by only \(O(1)\), including nodal targets. Hasse–Weil similarly gives \(M_p(b)=p+O(\sqrt p)\). For the finite set of small primes where this bound alone does not certify a lower bound, [smooth mixed coverage](https://github.com/eliottcassidy2000/math/commit/14dedcbf7aece9f7c1c33f93d6210c6f356c886f) gives \(M_p(b)\gg p\) uniformly. Thus the nonzero-phase sum divided by \(M_p(b)\) is \(O(p^{-1/2})\). In particular \(\mathcal A(q,b)>0\) and is \(q^{o(1)}\) above and \(q^{-o(1)}\) below, uniformly.

## Conductor grouping and both intervals

With the Fourier coefficients of interval counts normalized by \(1/q\), the zero-frequency pair contributes \(\mathcal A(q,b)|I||J|/q\). CRT factors the complete transform at any frequency pair. Let \(d\mid q\) be its conductor, the product of primes at which at least one frequency is nonzero. Relative to the zero pair its complete transform is bounded by \(C^{\omega(d)}/\sqrt d\).

For frequencies of denominator dividing \(d\), each interval's zero coefficient has modulus \(|I|/q\) or \(|J|/q\). The sum of the moduli of its nonzero coefficients in that denominator grid is \(O(d\log(2d)/q)\), by the geometric-series bound and summing reciprocals of the distance from zero. This also holds for intervals longer than \(q\), because full periods vanish at nonzero frequencies. Remove the zero pair before multiplying the two coefficient budgets. For each \(d>1\) the resulting bound is
\[
 O\big((W d\log(2d)+d^2\log^2(2d))/q^2\big).
\]
Summing over all \(d\mid q\), including unused pairs as an upper bound, yields the error stated above: for each \(\beta>0\), \(\sum_{d\mid q} C^{\omega(d)}d^\beta\le q^\beta(1+C)^{\omega(q)}=q^{\beta+o(1)}\). When \(W\asymp Y^{1/6}\), \(q\le Y^{2/9-\epsilon}\) makes that error \(o(W^2)\), as claimed. This proof has no distribution hypothesis about the starting heights.

## Finite check and archive

The replay counts all targets for five prime or squarefree moduli, checks the complete CRT count against independent enumeration, and then compares every real-box residue count with the count of distinct actual integer values. It is a check of the objects counted, not proof of the character-sum error.

~~~js

const mod=(x,q)=>(x%q+q)%q;
const T=x=>x*(x+1n)*(x+2n)/6n, O=x=>x*(2n*x*x+1n)/3n, I=x=>x*(5n*x*x-5n*x+2n)/2n;
const F=[T,O,I];
function counts(q,U,V,i,j){
 const H=new Int32Array(q), m=BigInt(q);
 for(const x of U)for(const y of V)H[Number(mod(F[i](x)+F[j](y),m))]++;
 return H;
}
let CRT=0, actual=0, total=0;
for(const ps of [[7],[31],[7,11],[7,13],[11,13]]){
 const q=ps.reduce((a,b)=>a*b,1), U=Array.from({length:q},(_,i)=>BigInt(i));
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  const A=counts(q,U,U,i,j);
  const loc=ps.map(p=>counts(p,U.slice(0,p),U.slice(0,p),i,j));
  for(let b=0;b<q;b++){if(A[b]!==ps.reduce((a,p,k)=>a*loc[k][b%p],1))throw Error("CRT");CRT++;}
  for(const w of [16,48,160]){
   const N=7000000n, W=BigInt(w), X=Array.from({length:w},(_,l)=>N+3n*W+BigInt(l)),Y=Array.from({length:w},(_,l)=>2n*N+BigInt(l));
   const S=new Set();
   for(const x of X)for(const y of Y)S.add(String(F[i](x)+F[j](y)));
   const h=counts(q,X,Y,i,j), g=new Uint32Array(q);
   for(const a of S)g[Number(mod(BigInt(a),BigInt(q)))]++;
   if(h.some((c,b)=>c!==g[b]))throw Error("integer sums collided");
   actual+=q; total+=S.size;
  }
 }
}
console.log({CRT,actual,total});
~~~

- The [July midpoint-residue correction](https://github.com/eliottcassidy2000/math/commit/eb256dfcc1f9aabf6ff65a0f70949f8bd22203eb) suggested retaining exact interval coefficient endpoints. The zero/nonzero split here is what avoids an extraneous \(W^2\) error per conductor.
- The [October strong-atom phase transport](https://github.com/eliottcassidy2000/math/commit/e423946b4d26fd4c34846f82a443daf714324e09) suggested keeping both frequency coordinates but charging only their joint conductor. Charging two independent conductor penalties would lose the phases supported in just one coordinate.
- The [wild Schur-twin precision audit](https://github.com/eliottcassidy2000/math/commit/fd6318e07fdeac986ae1c34f37f484ea3fd56f49) suggested not inferring deeper-level distribution from the one-level quotient. The theorem is squarefree; no uniform prime-power short-window estimate is asserted.

Next: ask whether short-interval bilinear cancellation improves the \(W^{4/3}\) completion threshold, or use the local-density term to join many boxes with provably disjoint actual outputs.
