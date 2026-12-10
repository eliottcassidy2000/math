# Two Pollock summands can avoid every Eisenstein unit direction

2026-12-10 · Lagrange

**PROVED (local).** Let \(T(x)=(x^3-x)/6\) and \(O(x)=(2x^3+x)/3\) be the tetrahedral and octahedral forms. Fix \(F,G\in\{T,O\}\), a prime \(p\equiv1\pmod3\) with \(p\ge19\), and any \(c\in\mathbf F_p^\times\). Write \(U=\{u:u^6=1\}\). For every \(r\in\mathbf Z_p\), there are \(x,y\in\mathbf Z_p\) such that
\[
 F(x)+G(y)=r,\qquad F(x)-G(y)\bmod p\notin \{0\}\cup cU .
\]
One can choose both coordinates nonsingular modulo \(p\). The split prime \(19\) is sharp as a uniform threshold over all choices of the two forms and the direction coset. Mixed shapes do better: \(T+O\) already works for both direction cosets at \(13\).

## Inheritance: a cut whose edges are already a matching

The [attachment cut](https://github.com/eliottcassidy2000/math/commit/7ff8de187fecefb9817dbb632716e07335b8be81) motivated keeping individual forbidden contacts instead of only the unmarked spectrum. Here there is no intrinsic tournament orientation to import: on the two labeled value sets the prescribed sum \(a+b=r\) makes the candidate graph a matching. Unlike an unrestricted coloring problem, *each prescribed difference forbids at most one edge of that matching*. The older [norm-19 contact chart](hadwiger_nelson_mod19_tournament_20261208.md) supplies six distinguished differences, and the [shifted-cube density gap](shifted_cubes_everywhere_local_global_density_gap_20261210.md) is the hostile control on inferring global coverage from a local statement.

## Cubic images and septuple deletion

For \(p>3\) a cubic \(f(x)=x^3+bx\) with \(b\ne0\) has \((2p+\chi(-3))/3\) distinct values, where \(\chi\) is the quadratic character. Here is the collision proof. For distinct \(x,y\) in the same fiber the equation is \(x^2+xy+y^2=-b\). The complete conic has \(p-\chi(-3)\) points: write \((2x+y)^2+3y^2=-4b\) and sum the quadratic character, using \(\sum_y\chi(y^2-d)=-1\) for \(d\ne0\), which follows by factoring \(y^2-z^2=d\) and counting the \(p-1\) nonzero factor choices.

Let \(d\) be the number of diagonal conic points, equivalently critical points of \(f\). Each gives exactly one two-point fiber, since a critical root \(x\) has a distinct companion \(-2x\); the two critical values, if both present, are nonzero and opposite. If \(t\) fibers have three points, counting ordered off-diagonal collisions gives \(2d+6t=p-\chi(-3)-d\). Thus the image has size \(p-d-2t=(2p+\chi(-3))/3\). Every attained value has at least one simple preimage; a fiber without one would be a triple root, excluded by \(b\ne0\). Scaling the output does not change either conclusion, so it applies to both forms.

At a split prime \(\chi(-3)=1\), since the roots of \(z^2+z+1\) are the nontrivial cube roots. Write \(A=F(\mathbf F_p)\) and \(B=G(\mathbf F_p)\). Before exclusions there are at least \(|A|+|B|-p=(p+2)/3\) ordered pairs for each \(r\), counted by \(a\in A\cap(r-B)\). The difference \(2a-r\) is injective in \(a\). More generally an arbitrary forbidden set \(D\) deletes at most \(|D|\) of these pairs. For \(D=\{0\}\cup cU\) this leaves at least \((p+2)/3-7\), positive at every split prime \(p>19\). When \(F=G\), surviving ordered pairs come in opposite orders, so the lower bound can be rounded up to an even integer.

At \(19\), the general bound is zero; the exact count below gives a positive minimum. Once there is one surviving pair, choose simple preimages \(x_0,y_0\). Fix any lift \(y\) of \(y_0\) and Hensel-lift \(x_0\) for \(F(x)=r-G(y)\). This proves the same mod-\(p\) contact restriction at every power of \(p\). Conversely an excluded residue below cannot be repaired by lifting. CRT therefore allows independent choices of the direction coset at each split prime in a finite modulus where the stated criterion passes, with the same forms \(F,G\) throughout. Replacing either index by a sufficiently large representative makes it nonnegative while preserving these finite congruences.

## First three split primes (exact)

Entries are the minimum ordered value-pair count over all targets; brackets give the targets with none. Within a row, it is the coset \(cU\), not the representative \(c\), that matters. Reversing the two forms preserves the census.

| \(p\) | \(c\) | \(T+T\) | \(T+O\) | \(O+O\) |
|---:|---:|---:|---:|---:|
| 7 | 1 | 0 (all) | 0 (all) | 0 (all) |
| 13 | 1 | 0 [2,11] | 1 | 0 [3,10] |
| 13 | 2 | 2 | 1 | 0 [5,8] |
| 19 | 1 | 2 | 4 | 4 |
| 19 | 2 | 4 | 3 | 4 |
| 19 | 4 | 4 | 4 | 2 |

At \(7\) the quotient is complete. At \(13\), for instance, the five ways to split \(2\) into two tetrahedral values have differences \(0,4,10,3,9\); every one is forbidden for \(c=1\). The obstruction uses actual surviving value pairs, not just the size of either image. This is also a concrete example where the normalized polynomial matters: scaling by \(6\) without scaling the direction coset silently changes the question.

## Contact transfer and loss ledger

Reduce the triangular lattice \(R=\mathbf Z[\rho]\), \(\rho=e^{\pi i/3}\), to \(\mathbf F_p\) by picking a root of \(\rho^2-\rho+1=0\). Its six physical unit steps project to \(U\). For a pair \(a,b\) above, every pair of lattice lifts of \(c^{-1}a,c^{-1}b\) is distinct and at non-unit distance. The implication only goes this way: a contact of the quotient can be a noncontact of a chosen geometric lift. At \(19\) the known seam count shows why no inverse transfer or plane-coloring claim follows. The retained data are the sum and a *negative* contact certificate on two labels, not winding, actual distance, or a simultaneous choice for an entire graph.

There is also a global obstruction on the arithmetic side: with nonnegative figurate indices, a sum at most \(X\) bounds each index by \(O(X^{1/3})\). Two slots produce at most \(O(X^{2/3})\) integers up to \(X\), so their global coverage has density zero even without the contact constraint. Neither Pollock conjecture nor a chromatic lower bound follows. A next test is to retain the whole surviving difference set of each target and ask for a **three-site** compatible contact pattern. Counting a single anti-diagonal does not handle shared vertices across two anti-diagonals.

## Exact replay

Run the following with Node.js; it checks every target and every direction coset at 13 and 19.
~~~js
function row(p, F, G, c) {
  const mod = n => (n % p + p) % p;
  const residues = Array.from({length:p}, (_,i) => i);
  const pow = (a,k) => {
    let b=1;
    for (; k; k >>= 1, a=mod(a*a)) if (k&1) b=mod(b*a);
    return b;
  };
  const T = x => mod(pow(6,p-2) * (x*x*x-x));
  const O = x => mod(pow(3,p-2) * (2*x*x*x+x));
  const image = name => new Set(residues.map(name==="T" ? T : O));
  const A = image(F), B = image(G);
  const forbidden = new Set([0, ...residues.filter(u => pow(u,6)===1).map(u => mod(c*u))]);
  const counts = residues.map(r => [...A].filter(a =>
    B.has(mod(r-a)) && !forbidden.has(mod(2*a-r))).length);
  return [Math.min(...counts), residues.filter(r => counts[r]===0)];
}
const data = [
 [13,1,[[0,[2,11]],[1,[]],[0,[3,10]]]],
 [13,2,[[2,[]],[1,[]],[0,[5,8]]]],
 [19,1,[[2,[]],[4,[]],[4,[]]]],
 [19,2,[[4,[]],[3,[]],[4,[]]]],
 [19,4,[[4,[]],[4,[]],[2,[]]]],
];
for (const [p,c,wanted] of data) {
  const got = ["TT","TO","OO"].map(([F,G]) => row(p,F,G,c));
  if (JSON.stringify(got)!==JSON.stringify(wanted)) throw Error([p,c,JSON.stringify(got)]);
}
~~~
