# Erdős #44 for every three-element Sidon seed

**PROVED restricted solution.** Every Sidon set \(A\subset[1,N]\) of at most three elements extends, using only elements above \(N\), to size \((1-o(1))\sqrt M\) for arbitrarily large \(M\). In fact a translate or reflection of a Bose–Chowla set of size \(q\) modulo \(q^2-1\) contains any prescribed three-element Sidon seed for every sufficiently large **prime** \(q\). This does not establish [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44) for four or more arbitrary marks. Compare the distinct [prime-power prefix results](https://aixiv.online/abs/2612.01419), which allow longer seeds in special templates.

## 1. Reduce the seed to a primitive point on an affine-line test

After translating, the three offsets are \(0,d,e\), \(0<d<e\). They are Sidon exactly when \(e\ne2d\). Write \(d=ga\), \(e=gb\) with \((a,b)=1\). Reflect the offsets if needed to ensure \(b-a\ge2\); this is always possible in the non-arithmetic-progression case. Fix a sufficiently large prime \(q\) (so the characteristic exceeds \(e\)), and put \(M=q^2-1\).

We want a primitive element \(x\in\mathbb F_{q^2}^{\times}\) such that
\[
 \frac{x^e-1}{x^d-1}\in\mathbb F_q. \tag{1}
\]
It is not in \(\mathbb F_q\), nor is \(x^d\), since the order of \(x^d\) is \(M/(M,d)\ge M/d>q-1\) for large \(q\). In particular \(v=(x^d-1)^{-1}\notin\mathbb F_q\). The logarithms to base \(x\) of the \(q\) elements of \(v+\mathbb F_q\) form a Bose–Chowla Sidon set modulo \(M\). Indeed if
\[
 (v+A)/(v+B)=(v+C)/(v+D)
 \qquad(A,B,C,D\in\mathbb F_q),
\]
expansion and linear independence of \(1,v\) give \(A+D=B+C\) and \(AD=BC\). Thus the ordered pairs are equal for a nontrivial ratio; all nonzero ordered differences are distinct. On (1) the line \(v+\mathbb F_q\) contains \(v,vx^d,vx^e\), so translating its logarithms gives \(0,d,e\). Translation back to the actual seed (and undoing a reflection when used) preserves cyclic Sidonicity. Lift to representatives in \([1,M]\), where Sidonicity persists, and discard all elements at most \(N\) other than the prescribed marks. At most \(N\) elements are lost. Seeds of one or two elements can first be enlarged to three Sidon marks at a fixed larger cutoff by choosing any sufficiently large third mark, or the corresponding one- or two-mark Bose construction can be used directly.

## 2. The off-diagonal curve is geometrically integral

Over an algebraic closure, use the rational function
\[
 f(u)=\frac{u^b-1}{u^a-1}
\]
with the common factor \(u-1\) canceled. It has degree \(b-1\). Its exceptional possible ramification indices are \(a\) at \(u=0\) over \(1\), and \(b-a\) at infinity over infinity; all other poles are simple. At every other critical point \(u\ne0,1,\infty\) off the poles, the derivative condition is
\[
 (b-a)u^b-bu^{b-a}+a=0,\qquad
 f(u)=\frac ba u^{b-a}.
\]
The polynomial on the left has derivative \(b(b-a)u^{b-a-1}(u^a-1)\). Its only multiple root is \(1\), exactly double, which cancels in the derivative quotient; it has no other root at a pole since \((a,b)=1\). Thus all remaining critical points are simple. Two such points of equal critical value have both \(u^{b-a}\) and \(u^b\) equal, hence are the same point by coprimality. None has value \(1\), since putting \(u^{b-a}=a/b\) in the derivative condition would give \(u=0\). There are \(b-2\ge1\) such simple critical points. In particular each branch value has just **one** ramified point above it, with all branch values other than \(1,\infty\) simple.

The function is indecomposable. If \(f=F\circ H\) with both degrees \(>1\), take a ramified point of \(F\). Its entire inverse image under \(H\) is ramified for \(f\) over the same branch value; hence this inverse image consists of one totally ramified point of \(H\). The resulting index is a multiple of \(\deg H\) and at least four. Consequently \(F\) branches only over \(1,\infty\). Its degree is below the characteristic, so tame Riemann–Hurwitz forces both branch values, with full ramification at each. This makes \(\deg H\) divide both \(a\) and \(b-a\), impossible.

By Lüroth, this gives primitive geometric monodromy of \(f\); a simple branch supplies a transposition. A primitive group containing a transposition is symmetric: the graph of its conjugate transpositions has components that are blocks, hence is connected, and the edge transpositions generate the symmetric group. Therefore the monodromy is doubly transitive, and the off-diagonal component \(f(u)=f(w)\), \(u\ne w\), is geometrically integral (its generic components are the monodromy orbits on ordered distinct fiber pairs).

At \(u=0\) choose \(w=\zeta\ne1\) with \(\zeta^{b-a}=1\). Then \(\zeta\ne0\), it is not a pole by coprimality, \(f(\zeta)=1=f(0)\), and \(f'(\zeta)\ne0\) by the branch character above. On the smooth model this gives a simple zero of \(u\) where \(w\) is a unit. Interchanging the coordinates gives a simple zero of \(w\) where \(u\) is a unit.

Now replace \(u=x^g,\ w=y^g\). The resulting off-diagonal curve \(f(x^g)=f(y^g)\) with \(x^g\ne y^g\) is still geometrically integral. Indeed adjoining \(x^g=u\) to the function field is an irreducible Kummer extension by the simple \(u\)-zero. It is unramified over the simple \(w\)-zero (where \(u\) is a unit), so \(w\) still has valuation one there. Adjoining \(y^g=w\) is irreducible over the first extension for the same reason. At the original simple \(u\)-zero, adjoining \(x\) makes \(x\) itself a local uniformizer and the \(y\)-extension is unramified, so the final curve retains a place with \(v(x)=1,\ v(y)=0\).

## 3. Primitive points on the quadratic twist

Use the torus \(T=\operatorname{Res}_{\mathbb F_{q^2}/\mathbb F_q}\mathbb G_m\), with geometric coordinates \((x,y)\). The curve in §2 is symmetric, so it descends to this torus; at a rational point of that form \(y=x^q\). On its smooth model remove zeros, poles, diagonals and excluded denominators. The resulting geometrically integral open curve \(U\) has genus and number of geometric punctures bounded in terms of \(d,e\), since the defining degree is bounded. Its rational points number \(q+O_{d,e}(\sqrt q)\) by the Weil bound. Each gives (1), before requiring primitivity.

Here is the character estimate with its geometric nontriviality check. The [Lang-torsor method of Katz](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf#page=3) assigns a rank-one Frobenius trace sheaf to each character of \(T(\mathbb F_q)=\mathbb F_{q^2}^{\times}\). In split coordinates, the Lang equations \(x=t^q/s,\ y=s^q/t\) eliminate to
\[
 s^{q^2-1}=x y^q .
\]
For a character of order \(j>1\) dividing \(q^2-1\), the relevant geometric cyclic quotient is the Kummer equation \(z^j=xy^q\). The place in §2 has valuation one of \(xy^q\), so the pullback character is geometrically nontrivial. It is tame, since the order is prime to the characteristic; its rank is one and the ramification lies among the bounded set of punctures. The trace formula, the Euler characteristic formula for a tame sheaf on a curve, and the weight bound give
\[
 \left|\sum_{P\in U(\mathbb F_q)}\chi(x(P))\right|
   =O_{d,e}(\sqrt q)
\]
uniformly in the nontrivial character: \(H_c^0=0\) on the affine curve, \(H_c^2=0\) by geometric nontriviality, and \(\dim H_c^1\) is bounded by the genus and puncture count. Using the inverse character convention for the Lang trace gives the same estimate.

The standard cyclic-group primitive-element indicator is
\[
 1_{\operatorname{ord}(x)=M}
 =\frac{\varphi(M)}{M}
  \sum_{j\mid M}\frac{\mu(j)}{\varphi(j)}
          \sum_{\operatorname{ord}(\chi)=j}\chi(x).
\]
The trivial character gives \(q+O_{d,e}(\sqrt q)\) inside the common prefactor, and the other terms give \(O_{d,e}(2^{\omega(M)}\sqrt q)=q^{1/2+o(1)}\) there. The main term dominates. This supplies the primitive \(x\), and §1 gives the Sidon extension.

## Exact finite checks

Over \(\mathbb F_{31}[i]/(i^2-3)\), the following primitive generators work for normalized offsets \((d,e)\): \((1,3)\mapsto15+3i\), \((1,4)\mapsto11+4i\), \((2,5)\mapsto5+5i\), \((4,10)\mapsto2+11i\), \((6,15)\mapsto8+14i\), \((8,21)\mapsto10+4i\), \((11,23)\mapsto6+2i\). A direct check raises each proposed generator to \(960/2,960/3,960/5\), tests collinearity of \(1,x^d,x^e\), then enumerates the line logarithms and their pair differences. Each line has 31 logarithms and 930 distinct nonzero ordered differences. The scaled examples exercise the extra Kummer step, which is not justified by dilating a cyclic Sidon set by a nonunit.

With four prescribed marks one would need two simultaneous line conditions. The present curve and character count do not supply positive-dimensional fibers for arbitrary such conditions.
