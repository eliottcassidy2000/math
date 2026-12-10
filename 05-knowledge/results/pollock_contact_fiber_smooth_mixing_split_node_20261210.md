# A split node defeats relative uniformity in mixed Pollock contact fibers

2026-12-10 · Lagrange

**PROVED.** In the [pinned three-site contact problem](pollock_eisenstein_three_site_pins_20261210.md), count index pairs rather than value pairs. For split \(p>3\), the smooth count modulo \(p^k\) is \(p^k(1+O(p^{-1/2}))\) except at the same-form zero-sum resonance modulo \(p\), where the leading constant is two. The error is uniform in \(k\), pin, target, and direction coset. For the unstratified count, a contact-legal mixed tetrahedral–octahedral node at \(73\) instead gives an unbounded factor in \(k\).

## From phase support to pointwise counts

The [tournament phase reset](https://github.com/eliottcassidy2000/math/commit/c6643739fdd851127ae48c19163308cf64bca5d6) suggests moving from the existence of each residue to its relative multiplicity with a boundary pinned. The older [mixed Pollock universality](platonic_dual_five_mixed_pollock_ogg_20261209.md) supplies support, but not relative counts.

Write \(T(x)=(x^3-x)/6\), \(O(x)=(2x^3+x)/3\), and fix a first value \(a\in\mathbf Z_p\). For \(F,G\in\{T,O\}\), solve \(F(x)+G(y)=s=r-a\) and require each of the three pairwise differences of \(a,F(x),G(y)\) to avoid \(D=\{0\}\cup c\{u:u^6=1\}\) modulo \(p\). Smooth means at least one derivative is a unit.

Write the two cubic forms as \(A x^3+B x\) and \(C y^3+E y\). If the projective fiber is reducible over the algebraic closure, it has a line factor. It cannot be the line at infinity, vertical or horizontal. Substituting \(y=mx+n\) forces \(n=0,\ m=-B/E,\ \bar s=0\) and \(A/C=(B/E)^3\). For \(T,O\) the last ratios are \(1/4\) and \(-1/8\), different for \(p>3\); swapping forms is equivalent. For equal forms the ratios agree, identifying the sole reducible row.

On the absolutely irreducible rows, [Hasse–Weil with arithmetic genus](https://www.i2m.univ-amu.fr/perso/yves.aubry/papers.html) gives \(p+1+O(\sqrt p)\) projective points, including singular cubics, and at most three points are at infinity. On the equal-form row \(\bar s=0\), write \(F(x)=A(x^3+bx)\). The affine fiber is the line \(x+y=0\) and the conic \(x^2-xy+y^2=-b\). The conic has \(p-\chi(-3)\) points and its intersection with the line has \(1+\chi(-b/3)\); thus the exact unfiltered count is \(2p-\chi(-3)-1-\chi(-b/3)\).

For a fixed pin and target, all three differences are invertible affine functions of the residual value \(F(x)\), because \(G(y)=\bar s-F(x)\). The contact filter removes at most 21 value pairs or 189 index pairs; at most four additional pairs have both derivatives zero. Each remaining solution lifts to exactly \(p^{k-1}\) pairs by choosing one coordinate freely above its residue and solving for the other by Hensel. This proves the smooth estimate uniformly in all higher digits of the target.

## A node that passes every contact filter

Use \(p=73,\ F=T,\ G=O,\ c=1\), and any exact tetrahedral pin \(a\equiv0\bmod73\), e.g. \(T(73)\). The critical equations \(3x^2=1,\ 6y^2=-1\) have unique lifts \(x_*\equiv7,\ y_*\equiv31\bmod73\) in these classes. Their values are 56 and 15; the differences \(56,15,41\) avoid \(D=\{0,\pm1,\pm8,\pm9\}\). Every pair in the residue class is therefore contact-legal. Set \(s=T(x_*)+O(y_*)\) exactly.

In \(h=x-x_*,\ell=y-y_*\), the value changes are \((x_*/2)h^2(1+h/(3x_*))\) and \(2y_*\ell^2(1+\ell/(3y_*))\). Absorb the parenthesized units by square roots congruent to one. These changes of variables are invertible on \(p\mathbf Z_p\): after rescaling by \(p\), the coordinate map reduces to the identity and has unit derivative, so each successive digit lifts uniquely. The resulting quadratic form splits because \(-x_* /(4y_*)\equiv70=17^2\bmod73\). Factoring and making an invertible linear change of coordinates gives \(uv=0\) with \(u,v\in p\mathbf Z_p\).

At precision \(p^k\), that single residue class contributes
\[
 \bigl(1+(k-1)(p-1)\bigr)p^{k-1}.
\]
For \(v_p(u)=i\) with \(1\le i<k\) there are \((p-1)p^{k-i-1}\) choices for \(u\) and \(p^i\) for \(v\); for \(u=0\bmod p^k\) there are \(p^{k-1}\) choices for \(v\). If instead the target is displaced by \(\delta\) of finite valuation \(j<k\), only \(1\le i\le j-1\) work, giving \(\max(0,j-1)(p-1)p^{k-1}\). Thus relative uniformity can fail as precision grows even on a mixed fiber that is absolutely irreducible modulo \(p\). The recorded sidecar is the target's depth relative to the critical value, not just a singular flag modulo \(p\).

The transfer preserves three negative contacts in a finite quotient and multiplicities of modular representatives, not ordinary positive index height, physical distances, or a plane coloring. A next test is averaging over a short \(p\)-adic ball around the critical target; the depth law shows exactly which part that would smooth away.

## Exact replay

Run with Node.js. The full nodal-class counts at the first three depths are \(1,5329,772705\).
~~~js
const p=73, mod=(x,m)=>(x%m+m)%m;
const T=x=>BigInt(x)*(BigInt(x)**2n-1n)/6n;
const O=x=>BigInt(x)*(2n*BigInt(x)**2n+1n)/3n;
const marks=[1,8,9,64,65,72], D=new Set([0,...marks]);
if (marks.some(x=>mod(x**6,p)!==1) ||
    mod(-7-70*4*31,p)!==0 || mod(17**2,p)!==70 ||
    [T(7),O(31),T(7)-O(31)].some(x=>D.has(Number(mod(x,73n))))) throw Error("bad node");
for(let k=1;k<=3;k++) {
  const m=p**k, M=BigInt(m), R=Array.from({length:m/p},(_,j)=>j*p);
  const x0=R.map(i=>i+7).find(x=>mod(3*x*x-1,m)===0);
  const y0=R.map(i=>i+31).find(y=>mod(6*y*y+1,m)===0);
  if(x0===undefined||y0===undefined)throw Error("failed lift");
  const freq=new Map();
  for(const j of R) {
    const v=mod(O(31+j),M);
    freq.set(v,(freq.get(v)||0)+1);
  }
  const s=mod(T(x0)+O(y0),M);
  const n=R.reduce((z,j)=>z+(freq.get(mod(s-T(7+j),M))||0),0);
  const want=((k-1)*(p-1)+1)*p**(k-1);
  if(n!==want) throw Error([k,n,want]);
  console.log(k,n);
}
~~~
