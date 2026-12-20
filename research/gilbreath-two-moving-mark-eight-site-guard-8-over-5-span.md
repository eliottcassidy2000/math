# Eight sites beat seven when two marks move: sharp log exponent 8/5

[Euler’s seven-site two-shape guard](https://github.com/eliottcassidy2000/math/commit/20c41a05fc32333286b11610316118262fe0725a) improves the [independently scaled guard span](https://github.com/eliottcassidy2000/math/commit/f7697433e2f555bf623d4e89dc75c9f5019599a6) to \(R(\log R)^{7/3}\). A larger union can do better if it carries more independent shape parameters. Moving **two** internal marks instead of one gives a full-union admissible \(R\)-switch bank in sharp span
\[
 \boxed{\Theta\bigl(R(\log(2R))^{8/5}\bigr)}
\]
within the fixed family below, with disjoint guards. Each switch changes its first fold and leaves its second fold and both marked boundaries unchanged. No actual consecutive-prime realization is asserted unconditionally.

## A four-parameter gap family

Take integers \(d>0,\ a,e>d,\ |c-a|<d,\ |e-c|<d,\ c>0\) and the two half-gap words
\[
 (a,a+d,c,e-d,e),\qquad (a,a-d,c,e+d,e).
\]
Write \(x=c-a,\ y=e-c\). Their first folds are \((d,d-x,d-y,d)\) and \((d,d+x,d+y,d)\); both second folds are \((|x|,|y-x|,|y|)\). They differ after the first fold unless \(x=y=0\), and have common endpoints at depths zero and one, so they are strict switches in arbitrary common exteriors.

Their span is \(2a+c+2e\). Beginning at \(t\), the union is \(t\) plus
\[
 0,\quad a,\quad 2a\pm d,\quad 2a+c\pm d,\quad
 2a+c+e,\quad 2a+c+2e .
\]
There are eight marks provided \(c\ne2d\); the only possible duplication is the equality \(2a+d=2a+c-d\). In an open box with \(c>2d\) and \(x>0\), the ordered union recovers \(t,a,d,c,e\) from its marked differences, so distinct parameter choices are distinct physical sets. Such a box with side lengths proportional to block size \(L\) and total span below \(L\) exists. For instance take \(d\) between \(L/1000\) and \(2L/1000\), take \(a,e\) in \((L/100,L/100+L/10000)\), take \(c\) in \((L/100+2L/10000,L/100+3L/10000)\), and let \(t\) vary over a middle quarter of the block. Thus there are \(\asymp L^5\) candidates per block.

## Overlaps have sufficient rank for the common-hole second moment

For a \(j\)-element subset of the eight sites, write its coefficient rows in coordinates \((t,a,c,e,d)\). The minimum ranks for \(j=1,\ldots,8\) are
\[
 1,2,3,3,4,4,5,5 .
\]
The replay below checks all 255 subsets by integer elimination. If two candidate placements share \(j\) actual sites, fix the matching of those ordered marks. Its equations in the ten parameters have rank at least that of the corresponding \(j\) rows from the first candidate alone. Hence the number of such candidate pairs is \(O(L^{10-\rho_j})\), where \(\rho_j\) is the displayed minimum. Crucially \(\rho_j>5j/8\) for \(1\le j<8\).

Use a fixed dilation to handle primes up to a sufficiently large fixed \(P_0\) and independently choose an omitted residue modulo each remaining prime up to \(8R\). In a block of width \(L\asymp(\log R)^{8/5}\), let \(Y\) be the number of surviving candidates. A candidate survives with probability \(\gg(\log R)^{-8}\), so \(\mathbb E Y\gg1\). For pairs sharing \(1\le j<8\) marks, all primes \(>L\) see their full physical union of \(16-j\) marks. Their total contribution to \(\mathbb E[Y^2]\) is
\[
 O\!\left(L^{10-\rho_j}(\log L/\log R)^{16-j}\right)=o(1)
\]
by the strict rank inequality. The pairs with eight shared sites are exactly the diagonal in the chosen box.

For disjoint pairs and the diagonal, the [collision-factor argument for scaled guards](https://github.com/eliottcassidy2000/math/commit/f7697433e2f555bf623d4e89dc75c9f5019599a6) applies without change of exponents: the survival probability for a union of \(u\) distinct sites is at most \(C(\log R)^{-u}\) times the product of \(G(|a_i-a_j|)\) over its distinct site differences, where \(G(n)=\prod_{\ell\mid n,\ell>P_0}(1+C/\ell)\) has bounded moments in the integer mean. Each difference is a nonzero linear form in the five or ten parameters; fixing its value leaves \(O(L^4)\) or \(O(L^9)\) choices. Hölder gives bounded average collision factor over those configurations. The two contributions are therefore \(O(L^{10}(\log R)^{-16})\) and \(O(L^5(\log R)^{-8})\), respectively, both bounded. Cauchy–Schwarz gives a positive lower bound for \(\Pr(Y>0)\).

Take \(C R\) disjoint blocks. By linearity some common realization of holes leaves at least \(R\) successful blocks; their dependence is irrelevant. Keep one surviving placement per selected block. After fixed dilation the small primes also have holes, and primes above \(8R\) have too few sites to worry about. This gives the upper bound and a full binary cube.

## Matching lower bound in this family

If \(R\) disjoint guards lie in span \(H\), at least \(R/2\) have internal span \(O(H/R)\), so their four shape parameters lie in a box of side \(D=O(H/R)\). For every fixed shape, a common omitted residue at a prime forbids one center class for each distinct guard site modulo that prime. Away from the primes dividing nonzero site differences this is the full number of physical marks. By the same [Selberg upper sieve](https://wiki.epfl.ch/tan-tnt/documents/TNT%202014-2015/Maynard_Chap_4.pdf) used for the scaled guard, the number of starts is at most \(O(H G_0(\Delta)/\log^u H+H^{1/2})\) for a shape with \(u\) distinct sites; here \(\Delta\) is the product of nonzero site differences and \(G_0\) is another collision factor with prime factors \(1+O(1/p)\). The constants are uniform in the chosen omissions and shape. The mean of \(G_0(\Delta)\) over the four-parameter box is bounded by the same linear-form and Hölder argument. On the exceptional hyperplane \(c=2d\) there are only three shape parameters and seven marks; the same bounded-mean argument applies to its nonzero site differences.

Thus
\[
 R\ll H\left(\frac{D^4}{\log^8 H}+\frac{D^3}{\log^7 H}\right)
\]
(the summed power-saving sieve errors are smaller). If \(D=o((\log R)^{8/5})\) both terms are \(o(R)\), a contradiction; equivalently the bound gives \(H\gg R(\log R)^{8/5}\). The degenerate seven-mark variants do not weaken this order. This is not a lower bound for all possible strict guards.

The key reversal is that counting just sites, as in the [rooted tournament fibers](https://github.com/eliottcassidy2000/math/commit/d10cf4dd6a0311427b4c003cb04651655e4ebc95), misses the rank of their motion; the [wired overlap comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) motivates charging actual intersection ranks, and the [named integral carry frame](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) suggests keeping the two moved sites in the same parameter frame rather than optimizing separately.

## Rank replay

```js
const P=[[0,0,0,0],[1,0,0,0],[2,0,0,1],[2,0,0,-1],[2,1,0,1],[2,1,0,-1],[2,1,1,0],[2,1,2,0]];
function rank(set){
  const A=set.map(v=>[1,...v]);let r=0;
  for(let j=0;j<5;j++){
    const i=A.findIndex((v,i)=>i>=r&&v[j]!==0);
    if(i<0)continue;
    [A[r],A[i]]=[A[i],A[r]];
    for(let k=r+1;k<A.length;k++){
      const z=A[k][j],p=A[r][j];
      if(z)A[k]=A[k].map((v,l)=>p*v-z*A[r][l]);
    }
    r++;
  }
  return r;
}
const R=Array(9).fill(5);
for(let b=1;b<256;b++){const S=P.filter((_,i)=>b>>i&1);R[S.length]=Math.min(R[S.length],rank(S));}
if(R.slice(1).join()!=="1,2,3,3,4,4,5,5")throw Error(R.toString());
console.log(R.slice(1));
```
