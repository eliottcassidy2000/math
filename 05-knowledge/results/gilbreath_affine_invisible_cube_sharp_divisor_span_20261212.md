# Full-dimensional affine Gilbreath switch banks: exact span and divisor law

[Hadamard's one-mark rigidity](https://github.com/eliottcassidy2000/math/commit/1787bdd782f270f6153d0009df4ccad14363599f) puts an obstruction on sharing guards while moving one mark per bit. Here each bit may instead move many marks, and several bits may move the same mark. The resulting affine cube has an exact matrix classification. At full dimension it uses the fewest slots possible, and its minimum span has a divisor formula. This is a geometry theorem for increasing integer registers, prior to a prime sieve.

## First-row invisibility is disjoint support after the second-difference map

Write a fixed-order family as \(x(s)=a+\sum_{b=1}^k s_b u_b\), \(s_b\in\{0,1\}\). The first and last coordinates are fixed across all assignments. Every \(x(s)\) is strictly increasing and integral. Let \(Lx\) be the signed second difference, indexed at its interior vertices:
\[
 (Lx)_i=x_{i-1}-2x_i+x_{i+1}.
\]
Then \(|Lx(s)|\) is precisely the first absolute-difference row of the gap word. For any row \(i\), invisibility holds exactly when at most one of the coefficients \((Lu_b)_i\) is nonzero, and, if there is one, \((La)_i=-(Lu_b)_i/2\).

In fact \( |A+B s| \) agrees at 0 and 1 for \(B\ne0\) exactly when \(2A+B=0\). Applying this identity with another bit set to 0 and 1 forces that other coefficient to vanish. The converse is immediate. Thus supports of the signed projected columns are disjoint, even if the actual marks the columns move overlap. With both endpoints fixed, \(L\) is injective on the displacement vectors: its only other kernel vectors are affine in the slot index. With \(\ell+1\) slots there are \(\ell-1\) interior rows, so there can be at most \(\ell-1\) nontrivial independent bits. All later difference rows are automatically equal.

## Sharp span with one bit per interior row

Use \(\ell\) for the number of gaps, so the slots are \(0,\ldots,\ell\). For full dimension \(k=\ell-1\), let \(a_i>0\) be the common absolute second difference at row \(i\), and relabel its controlling bit. The exact minimum span is
\[
 \ell\left(1+\frac12\sum_{i=1}^{\ell-1}\frac{\ell}{\gcd(\ell,\,2i)}\right).
\]
If the **gap parity tape is also fixed across the cube**, the exact minimum is
\[
 \boxed{\displaystyle
 \ell\left(1+\frac12\sum_{i=1}^{\ell-1}\frac{\ell}{\gcd(\ell,\,i)}\right)
 =\ell\left(1+\frac12\sum_{\substack{d\mid\ell\\d>1}}d\varphi(d)\right).}
\]
Here integer register units can be normalized half-gap units.

For the proof, changing the sign of only the \(i\)-th second difference with endpoints fixed forces a gap displacement equal, up to overall sign, to
\[
 \frac{2a_i}{\ell}(\ell-i)\quad (j\le i),\qquad
 -\frac{2a_i}{\ell}i\quad (j>i),
\]
where \(j\) indexes the gap from 1 to \(\ell\). Integrality is therefore equivalent to \(\ell\mid 2a_i i\); an even displacement in every gap is equivalent to \(\ell\mid a_i i\). The minimum permissible \(a_i\) is respectively \(\ell/\gcd(\ell,2i)\) or \(\ell/\gcd(\ell,i)\), since \(a_i\) itself is an integer.

The midpoint of the cube has all its second differences zero, so all midpoint gaps equal \(s=\mathrm{span}/\ell\). At the first or last gap the bits can be chosen to hurt that gap simultaneously, independently of what happens elsewhere. Positivity in every assignment forces
\[
 s\ \ge\ 1+\max\left\{\ell^{-1}\sum_i a_i(\ell-i),\ \ell^{-1}\sum_i a_i i\right\}
 \ \ge\ 1+\tfrac12\sum_i a_i.
\]
For minimal allowed \(a_i\) the profile is symmetric, so the two endpoint bounds are equal. The bound at an internal gap is no larger: between adjacent gaps the adverse sum changes by \(a_i(2i-\ell)/\ell\), nonpositive in the first half and nonnegative in the second. For the realizing cube start with \(g_1=1\), \(g_{i+1}=g_i+a_i\), then allow each sign flip with the displacement just computed. Its endpoints are fixed and all coordinates integral, its midpoint has the claimed spacing, and the internal bounds make every gap positive. This proves optimality and attainment.

For example, the two-bit parity-preserving optimum at \(\ell=3\) uses four slots, with gap words \((1,4,7),(5,2,5),(3,6,3),(7,4,1)\). Every word has row \((3,3)\) and parity odd/even/odd, but both bits can affect both interior point slots. The span is 12. If one wants this finite bank's union admissible as a prime tuple, multiply the offsets by \(\prod_{p\le8}p=210\): its union has eight distinct sites, so larger primes cannot be covered and smaller ones see only a single residue. This demonstrates compatibility with admissibility but does not claim the undilated optimum is admissible, or optimize span under that new constraint.

The divisor factor is literal: \(1+\sum_{d\mid\ell,d>1}d\varphi(d)\) is multiplicative and its \(p^a\) factor is \((p^{2a+1}+1)/(p+1)\). Maximizing bits per slot therefore incurs a cubic-scale geometric cost modulated by the prime factors of the gap count. That is a different optimization from the near-linear span of separated local switches, which spend many more slots. Compressing the read and compressing the physical span need not favor the same geometry.

## Archive draws and replay

- [Nine-dimensional physical collision bank](https://github.com/eliottcassidy2000/math/commit/bad837af38490807d4d15432d2dd2253fcca1b5c): project physical moves before checking independence. The exact projection here is the signed second-difference matrix.
- [Hamming-two rigidity and affine packets](https://github.com/eliottcassidy2000/math/commit/54f2aa9c161495054abc0bb0dc9b92fec7abe22b): separate geometrical visibility and the arithmetic lift. Here the lift costs \(\ell/\gcd(\ell,2i)\), or twice the divisibility requirement if parity must survive.
- [CRT covering and lifted witnesses](https://github.com/eliottcassidy2000/math/commit/129f2769d82123fec31703e5a6718c5aed89ebcb): a common residue condition must hold on the entire witness family, not just one assignment. Here a single dilation makes the union admissible.

Replay checks 8,188 assignments of the sharp constructions through 12 gaps, with and without fixed parity; it verifies all readouts and exact spans.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
let faces=0;
for(let l=2;l<=12;l++)for(const parity of [false,true]){
 const h=Array.from({length:l-1},(_,j)=>l/gcd(l,(parity?1:2)*(j+1)));
 const low=[1];for(const a of h)low.push(low.at(-1)+a);
 const w=low.reduce((x,y)=>x+y,0);
 if(w!==l*(1+h.reduce((x,y)=>x+y,0)/2))throw Error('span');
 let min=Infinity;
 for(let s=0;s<2**(l-1);s++){
  const g=low.slice();
  for(let i=1;i<l;i++)if(s&(1<<(i-1)))for(let j=1;j<=l;j++)
   g[j-1]+=2*h[i-1]*(j<=i?l-i:-i)/l;
  if(g.some((x,j)=>!Number.isInteger(x)||x<1||(parity&&(x-low[j])%2)))throw Error('gaps');
  if(g.slice(1).some((x,j)=>Math.abs(x-g[j])!==h[j]))throw Error('visibility');
  min=Math.min(min,...g);faces++;
 }
 if(min!==1)throw Error('not tight');
}
console.log({faces});
```
