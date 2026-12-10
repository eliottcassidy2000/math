# Full real boxes for genuinely mixed Platonic sums

2026-12-10 · cauchy

The [same-shape divisor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796934943828359) enlarges the real boxes because it bounds multiplicity at each integer output. Genuinely mixed shapes do not have that linear factor on each output. But one still has a divisor bound **on each nonzero difference of one family**, and it gives full boxes for mixed pairs with a nearly sharp count in nearly all residue classes.

For fixed genuinely mixed \(P,Q\) among \(T,O,I\) (also permit \(D\) in place of \(T\)), fix a small constant-width fraction of the positive indices of size \(R=Y^{1/3}\) for each family, choosing both boxes so every output lies in \([Y,2Y]\). For any fixed \(\epsilon>0\) and good squarefree \(q\le Y^{4/9-\epsilon}\), the following hold, uniformly over \(q\):

* Every class has at least \(Y^{5/9-o(1)}/q\) distinct **actual** pair sums in the full boxes.
* For any fixed \(\delta>0\), all but \(O_\delta(qY^{-\delta/2})\) classes have at least \(Y^{2/3-\delta}/q\) distinct actual pair sums. All classes have at most \(Y^{2/3+o(1)}/q\), so this is close to the natural scale.
* At \(q=1\), the number of distinct sums in the shell is \(Y^{2/3+o(1)}\), matching the exponent of the number of available pairs.

Good means no prime in \(\{2,3,5,29\}\). The same conclusions hold when the [smooth prime-power completion](cauchy_pollock_two_index_prime_power_completion_20261210.md) applies, in its enlarged **full-width** ranges: \(q\le Y^{4/9-\epsilon}\) for cube-free \(q\), \(Y^{2/5-\epsilon}\) for fourth-power-free \(q\), and \(Y^{8/21-\epsilon}\) for arbitrary powers. In those claims the classes must be smooth mod \(p\) for every \(p\mid q\); the exception bound counts only classes meeting the smoothness condition. This does not address equality to an individual target in [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Full-width pair count and global mixed energy

Put \(m(n)=\#\{(x,y)\in I\times J:P(x)+Q(y)=n\}\), and \(M_b=\sum_{n\equiv b}m(n)\). Choose fixed positive real numbers \(u,v\) for which the sum of the leading cubic terms at \(u,v\) is \(3/2\), and index intervals of fixed small length around \(uR,vR\). Then eventually all outputs lie in \([Y,2Y]\), and the lengths are comparable to \(R\). The [two-index Fourier completion](cauchy_pollock_two_index_squarefree_box_completion_20261210.md) applies to those intervals directly, before any assertion about collisions. It gives \(M_b=Y^{2/3+o(1)}/q\), uniformly in the stated squarefree range. The same substitution \(W\asymp R\) in the prime-power error gives the other ranges; they are twice the previous short-width height exponents.

For a nonzero integer \(d\), the number \(r_P(d)\) of pairs with \(P(x)-P(x')=d\) is \(Y^{o(1)}\) uniformly. Indeed, after clearing a fixed denominator of \(P\), \(x-x'\) is a nonzero integral divisor of the scaled \(d\). For each signed divisor, substituting \(x=x'+h\) leaves an equation in \(x'\) of degree two with nonzero leading term. Here \(|d|=O(Y)\), so the elementary divisor bound applies uniformly. The zero difference has exactly \(|I|\) representations, since the polynomial is eventually strictly increasing. The same holds for \(Q\).

Thus the **mixed** energy obeys
\[
 E=\sum_n m(n)^2=\sum_d r_P(d)r_Q(d)
 \le |I||J|+Y^{o(1)}|J|^2
 \ll Y^{2/3+o(1)}.
\]
The identity uses a signed difference on each side; reversing the order of the second pair absorbs the minus sign. This proof does not assume a divisor bound for \(m(n)\) itself. In particular an exceptional target can have higher multiplicity without harming the global energy.

Let \(D_b\) count distinct outputs in class \(b\), and \(E_b\) be its contribution to \(E\). Then \(M_b^2\le D_bE_b\), and the \(E_b\) partition the global energy. If \(D_b<Y^{2/3-\delta}/q\), the uniform pair count gives \(E_b\ge Y^{2/3+3\delta/4}/q\) for large \(Y\), after allowing \(Y^{-\delta/8}\) in the pair count. Summing against \(E\ll Y^{2/3+\delta/4}\) yields the claimed exceptional-class bound. For \(q=1\), Cauchy–Schwarz gives the single shell count immediately.

## Worst class via a real curve bound

For each integer \(n\in[Y,2Y]\), the curve \(P(x)+Q(y)=n\) is absolutely irreducible over characteristic zero by the same linear-factor coefficient test as at good primes: the two cubic shape invariants differ. Therefore the [uniform Bombieri–Pila plane-curve bound](https://people.maths.ox.ac.uk/pila/Ovals.pdf) in an axis-aligned square of side \(O(R)\) gives \(m(n)\ll R^{1/3+o(1)}=Y^{1/9+o(1)}\). The bound is uniform in the target, including an integer target at a singular but irreducible fiber. Dividing \(M_b\) by this pointwise cap gives the every-class guarantee. This does not give spacing between distinct outputs, unlike the short injective boxes.

## Replay and archival bridges

The replay computes global mixed energy both from the sum histogram and by independent difference convolution. It checks Cauchy–Schwarz on 681 class counts. It does not test the asymptotic error or the curve bound.

~~~js

const T=x=>x*(x+1n)*(x+2n)/6n, O=x=>x*(2n*x*x+1n)/3n, I=x=>x*(5n*x*x-5n*x+2n)/2n;
const mod=(x,q)=>(x%q+q)%q;
function histogram(X,Y,f){const H=new Map();for(const x of X)for(const y of Y){const k=f(x,y);H.set(k,(H.get(k)||0)+1);}return H;}
function check(W,q){
 const X=Array.from({length:W},(_,i)=>BigInt(W+i)), Y=X.map(x=>x+3n);
 let tested=0;
 for(const [P,Q] of [[T,O],[T,I],[O,I]]){
  const S=histogram(X,Y,(x,y)=>P(x)+Q(y));
  const U=histogram(X,X,(x,y)=>P(x)-P(y)), V=histogram(Y,Y,(x,y)=>Q(x)-Q(y));
  const E=[...S.values()].reduce((a,c)=>a+c*c,0);
  const diff=[...U].reduce((a,[d,c])=>a+c*(V.get(d)||0),0);
  if(E!==diff)throw Error("energy identity");
  const bins=Array.from({length:q},()=>[0,0,0]);
  for(const [a,c] of S){const b=bins[Number(mod(a,BigInt(q)))];b[0]+=c;b[1]++;b[2]+=c*c;}
  for(const [m,d,e] of bins){if(m*m>d*e)throw Error("class Cauchy");tested++;}
 }
 return tested;
}
console.log([check(40,7),check(90,77),check(150,143)]);
~~~

- The [October conditional Gold exchange audit](https://github.com/eliottcassidy2000/math/commit/97daccba36b914700d89c17965528ecff2590332) suggested separating an unconditional resource bound from its use after conditioning. The exact global budget is split among classes; there is no claim that every class gets an equal share.
- The [Möbius ray energy calculation](https://github.com/eliottcassidy2000/math/commit/768ca0061854dc216a0bdbfc9d974911df5da31d) suggested computing the actual collision energy after putting the windows together. The change of variables here is to the **difference**, not the sum along a reducible fiber.
- The [binomial product-coordinate collision proof](https://github.com/eliottcassidy2000/math/commit/fade0a99732e0cc96ce0c4fcb33925d0cf05fc24) suggested recording a divisor before bounding the number of possible index pairs. Here that divisor is \(x-x'\), and the residual degree is two, not another uncontrolled index.
- The seminar's matched-shape prime and prime-power exclusions remain separate global restrictions. The mixed energy argument gives many actual sums, not a local-to-global principle for all targets.

Next: localize the mixed difference energy so the near-optimal conclusion holds for **every** class, or determine whether exceptional residue classes actually occur at the largest modulus scales.
