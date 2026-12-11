---
status: PROVED
scope: Exact relative integral torsion at the split multiplicative prime of the level-11 isogeny class; no absolute shtuka construction
date: 2026-12-11
---

# One extra cyclotomic digit in the level-11 Tate pants

Take \(K=\mathbb Q_{11}\). Write \(E_1,E_2,E_3\) for the
[LMFDB curves \(11.a1,11.a2,11.a3\)](https://www.lmfdb.org/EllipticCurve/Q/11/a/),
in that order. They have the same rational isogeny class and even
the same minimal discriminant at the two ends of the 5-isogeny
chain. Nevertheless:

1. If \(q_i\) are their Tate periods, then
   \(q_1^5=q_3^5=q_2\), but \(q_1/q_3\) is the primitive fifth
   root of unity reducing to \(4\) modulo \(11\).
2. At depth \(5^r\), the two endpoint torsion fields together
   recover exactly one more unramified cyclotomic digit than
   either endpoint does alone. The intersection has ramified
   degree \(5^{r-1}\) over the common cyclotomic base.
3. For a joint lift of a Frobenius power nonzero modulo \(5^r\),
   both endpoints cannot have an invariant cyclic line transverse
   to the cyclotomic line at depth \(5^r\). Each endpoint
   separately can have one. The obstruction is integral and
   does not affect separate characteristic polynomials.

These are a relative-mark continuation of the
[level-11 elliptic comparison](https://github.com/eliottcassidy2000/math/commit/470cbc4c1fbfbfb423434305b197a026c1db4322)
and the [integral Kummer tests](https://github.com/eliottcassidy2000/math/commit/8b95a17aaea5e77701695dccaf9b2224ecff8ec9).
The [finite stable-line martingale](https://github.com/eliottcassidy2000/math/commit/c3cd96091cbddfdb8dcc5bd718f3f94739ead535)
studies a different problem, the distribution of Frobenius at
varying good primes of one marked curve. Here the prime stays
fixed at the bad place, and the two endpoint representations are
restricted from the **same** local Galois group.

## 1. Two different fifth-root branches of the same period

All three curves have split multiplicative reduction at 11
(the common local Euler factor is \(1-T\)); the Tate valuations
are \(1,5,1\), read from the pole orders of \(j\). The
[Tate uniformization](https://ma.huji.ac.il/~deshalit/new_site/files/Modularity_Notes_2023.pdf)
gives \(j(q)=q^{-1}+744+\cdots\), hence the leading unit of
\(q_i/11^{v_{11}(q_i)}\) is the residue of the unit of \(j_i^{-1}\).
The arithmetic is:
\[
\begin{array}{c|c|c|c}
i & j_i & v_{11}(q_i) & q_i/11^{v_{11}(q_i)}\pmod{11}\\\hline
1&-52893159101157376/11&1&10\\
2&-122023936/11^5&5&10\\
3&-4096/11&1&8
\end{array}
\]
On split Tate curves an isogeny lifts to a power map \(z\mapsto
z^a\), with \(q_{\rm source}^a=q_{\rm target}^b\) and degree
\(|ab|\). The [isogeny matrix](https://www.lmfdb.org/EllipticCurve/Q/11/a/)
has degree 5 from either endpoint to the middle.
Valuations force \(a=5b\); taking positive exponents, \(a=5,b=1\).
Thus \(q_1^5=q_3^5=q_2\). The ratio \(q_1/q_3\) is a fifth
root of unity with residue \(10/8=4\) in \(\mathbb F_{11}\).
Let \(\zeta\) be that root, uniquely lifted from the residue.
The two unmarked local invariants (the period valuation and
separate characteristic polynomials) cannot see which branch
was chosen.

## 2. The joint field and the relative Frobenius formula

Let \(n=5^r\), \(r\ge1\), \(K_r=K(\mu_n)\).
The order of 11 modulo \(5^r\) is \(5^{r-1}\), since
\(v_5(11^f-1)=1+v_5(f)\) for positive \(f\).
Thus \(K_r/K\) is unramified of degree \(5^{r-1}\).
Choose \(\xi\in\mu_{5n}\) with \(\xi^n=\zeta\), put
\(\eta=\xi^5\), and take \(u^n=q_3\).
In the Tate frames the root generators for \(E_3,E_1,E_2\)
can respectively be \(u,\xi u,u^5\), and all use \(\eta\)
as cyclotomic generator.

Over \(K_r\), write \(L_3=K_r(u)\) and \(L_1=K_r(\xi u)\).
Both are totally ramified cyclic of degree \(n\): their defining
binomials are Eisenstein and all \(n\)-th roots of unity are
already present. Their compositum is \(L_3(\xi)=L_3 K_{r+1}\).
Because the factors are ramified and unramified, respectively,
its Galois group over \(K_r\) is \(C_n\times C_5\).
Their intersection is exactly \(K_r(u^5)\): it is contained in
both since \((\xi u)^5=\eta u^5\), and degrees give equality.
This is also the middle curve's \(n\)-torsion field over \(K_r\).
Each single endpoint has no further unramified subfield over
\(K_r\), whereas their comparison recovers \(K_{r+1}\).

For \(g\in G_K\), write \(a\) for its action on \(\eta\),
and \(b_i\) for its upper-right Tate matrix coordinate in
\(\begin{pmatrix}a&b_i\\0&1\end{pmatrix}\).
If \(f\) is its unramified Frobenius coordinate (read modulo
\(5^r\)), then
\[
 a=11^f\bmod n,\qquad b_2=5b_3,\qquad
 b_1-b_3=(11^f-1)/5\bmod n.
\]
Indeed \(g(\xi)/\xi=\eta^{(11^f-1)/5}\).
The difference is a bijective function of \(f\bmod 5^r\);
the valuation identity shows distinct exponents give distinct
differences. In these simultaneous frames it reads one extra
digit compared with \(a\) alone. Rechoosing root vectors changes
the difference by a multiple of \(a-1\); in particular the
transverse-line obstruction below is independent of that choice.
On inertia the difference is zero. After rationalizing the
5-adic lattice, the relative cocycle \((\chi_5-1)/5\)
is removed by adding a rational cyclotomic multiple \(1/5\)
to a lift. This change is not integral. Already modulo five,
the endpoints have distinct fixed fields and hence cannot be
isomorphic even as unframed local Galois modules.

## 3. A sharp invariant-line obstruction

A transverse free cyclic line modulo \(n\) has the unique form
spanned by \((y,1)\), \(y\in\mathbb Z/n\). It is fixed by \(g\)
precisely when \((a-1)y+b_i=0\bmod n\).
For \(f\ne0\bmod5^r\), let \(s=v_5(f)\), so \(s<r\).
Then \(\gcd(a-1,n)=5^{\min(s+1,r)}\).
The two endpoint translations differ by an element of exact
valuation \(s\). They cannot both be divisible by the gcd.
Holding \(f\) fixed, inertia lets \(b_3\) run through the
entire \(\mathbb Z/n\), by total ramification of the root
field over the unramified cyclotomic base. Each endpoint's
solvability condition holds on a distinct, disjoint inertia
coset of relative size \(5^{-\min(s+1,r)}\). On its admissible
coset it has exactly \(5^{\min(s+1,r)}\) transverse fixed lines.
For \(f=0\bmod5^r\), the conditions coincide; both have all
\(n\) transverse lines when \(b_3=0\) and none otherwise.
The cyclotomic line itself is not in this count.

In particular at depth five the two endpoints have the same
characteristic polynomial for each local Galois element, but
under a lift of arithmetic Frobenius at most one endpoint can
carry a fixed transverse pentagon. Modulo five the determinant
is one, so an invariant transverse cyclic generator is actually
fixed, not just rotated by a scalar. This gives a concrete
integral test for a marked elliptic/pants comparison: keep the
two root choices in the same comparison before forgetting
the torsion generators. It is not a global construction across
different primes and does not furnish an absolute shtuka.

## Replay

The elementary replay evaluates the three Weierstrass models'
invariants and Tate unit residues; it checks 16,275 choices of
Frobenius and inertia coordinates and 1,968,875 candidate slopes
through depth \(5^3\). It tests the formulas, while the field
and isogeny arguments above prove them at every depth.

~~~javascript
const models=[[-7820n,-263580n],[-10n,-20n],[0n,0n]];
const vals=models.map(([a,b])=>{
 const b2=-4n,b4=2n*a,b6=1n+4n*b,b8=-b6-a*a;
 const c4=b2*b2-24n*b4,c6=-b2*b2*b2+36n*b2*b4-216n*b6;
 const D=-b2*b2*b8-8n*b4*b4*b4-27n*b6*b6+9n*b2*b4*b6;
 if((c4*c4*c4-c6*c6)!==1728n*D)throw Error("invariants");
 let t=D,v=0;while(t%11n===0n){v++;t/=11n;}
 const mod=x=>Number((x%11n+11n)%11n); const r=Array.from({length:11},(_,i)=>i).find(i=>i*mod(c4*c4*c4)%11===mod(t));
 if(!Array.from({length:11},(_,i)=>i*i%11).includes(mod(-c6)))throw Error("nonsplit");
 return [v,r];});
if(JSON.stringify(vals)!==JSON.stringify([[1,10],[5,10],[1,8]]))throw Error("q units");
let cases=0,slopes=0;
for(let r=1;r<=3;r++){
 const n=5**r,data=[];let F=1;
 for(let f=0;f<n;f++){
  const a=F%n,d=(F-1)/5;data.push(d);
  let s=0,x=f;while(s<r&&x%5===0){s++;x/=5;}
  const g=5**Math.min(s+1,r);
  for(let b=0;b<n;b++){
   let m1=0,m3=0;
   for(let y=0;y<n;y++){if(((a-1)*y+b+d)%n===0)m1++;if(((a-1)*y+b)%n===0)m3++;slopes++;}
   if(m1!==((b+d)%g===0?g:0)||m3!==(b%g===0?g:0)||f!==0&&m1*m3!==0)throw Error("relative obstruction");cases++;
  }
  F=F*11%(5*n);
 }
 if(new Set(data).size!==n)throw Error("lost Frobenius digit");
}
console.log({vals,cases,slopes});
~~~
