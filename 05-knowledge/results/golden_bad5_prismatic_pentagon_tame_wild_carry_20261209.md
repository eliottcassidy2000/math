# The unsplit golden operator at 5: a local prism, a descent obstruction, and an integral pentagon

**PROVED:** no finite torsion-free scalar Frobenius lift on the ramified golden or golden-quintic specializations; an effective rank-two Frobenius comparison on one explicit bounded prism; an obstruction to descending its multiplication as a prismatic F-crystal over \(\mathbb Z_5\); the exact tame/wild contact deficit for the actual golden quintic and a four-input pentagon of normalization carries. **OPEN:** an absolute shtuka on the arithmetic base. The positive construction here is local; the negative one specifies exactly which extra datum cannot be carried by the usual prismatic category.

Inherit the [golden-quintic ray and bad prime](golden_colors_quintic_euler_20261203/PRIME_PHASE.md), the [curried golden product and signed carries](curried_golden_euler_and_zeckendorf_20261209/README.md), the [11/89 integral-frame comparison](absolute_golden_11_89_square_frame_trace_jets_20261209.md), [marked Neményi pressure gluing](four_vertex_pentagon_quartet_atlas_20261206/NEMENYI-COHERENCE.md), [its fixed stress samples](nemenyi_five_eleven_deletion_20261208/README.md), and [Mac Lane versus coarse base change](mac_lane_six_functions_quartet_ports_20261208.md). Above all retain three distinctions: invertibility of a matrix, Frobenius on its spectral algebra, and Frobenius comparison between different fibers.

## 1. What the scalar picture loses at 5

Set \(\varpi=2\phi-1\). The golden integer algebra at 5 is \(R=\mathbb Z_5[\varpi]\), \(\varpi^2=5\). Suppose a nonzero 5-torsion-free ring \(C\), with 5 noninvertible, contains an element \(\varpi\) with that relation and has a ring lift \(\sigma\) of fifth-power Frobenius mod 5. Since \(\varpi^5=25\varpi\), we must have \(\sigma(\varpi)\in5C\). But then \(5=\sigma(\varpi)^2\in25C\), contradicting torsion-freeness and noninvertibility. This does not say \(\phi\) is not a unit: its norm is \(-1\), and it is a unit in \(R\). The two simultaneous demands were “retain this golden algebra integrally” and “admit a Frobenius endomorphism.” Enlarging the coefficient ring within the stated class does not help.

The Fibonacci matrix \(M=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\) is unimodular. Its reduction is \(3I+N\), with \(N\ne0,\ N^2=0\). Its fifth power is \(5M+3I\), hence reduces to \(3I\). Splitting its double eigenvalue into scalar lines loses exactly this square-zero part. Keeping a matrix does **not** give a Frobenius lift on \(\mathbb Z_5[M]\), which is the same forbidden ring. The coefficient Frobenius on \(\mathbb Z_5\) fixes the *entries* of \(M\); that is not the operation \(M\mapsto M^5\). Even over \(\mathbb Q_5\) those matrices are not conjugate (traces 1 and 11). Any comparison using the words “Frobenius” and “golden return” should specify which of these three operations is meant.

The old quintic has the same absolute scalar obstruction at 5. For \(f(X)=X^5-5X^3+5X-3\), let \(z\) be a root of \(f(3+z)\). This shifted polynomial is Eisenstein: its constant is 120, its other non-leading coefficients are divisible by 5, and the leading is 1. It follows that \(z^5\in5C\), so any such lift would send \(z\) into \(5C\). Substituting an element of \(5C\) into the shifted polynomial leaves \(120=5\cdot24\) modulo \(25C\), which cannot vanish. This is compatible with the old inertia computation: the Artin Euler factor at 5 is 1, but omission of that Euler factor emphatically does not mean the integral coefficient ring is trivial.

## 2. A local positive construction, and the exact reason it cannot descend as an algebra

Take \(A=\mathbb Z_5[[t]]\), \(d=t-5\). With the ordinary Frobenius \(\varphi_0(t)=t^5\), the finite free algebra \(B=A[y]/(y^2-t)\) admits \(y\mapsto y^5=t^2 y\). The linearized map \(\varphi_0^*B\to B\) is \(\operatorname{diag}(1,t^2)\) in the ordered basis \(1,y\). But inverting \(d\) does **not** invert \(t\) (for example, reduce at \(t=0\) and invert 5); this is the wrong modification divisor. The deformation alone was not the repair.

**Retune the Frobenius on the same underlying ring:**
\[
                \varphi(t)=t d^4,\qquad \varphi_B(y)=d^2y .
\]
This really is a bounded prism \((A,(d))\) over \(\mathbb Z_5\). The lift is fifth power mod 5; in the 5-torsion-free ring it defines the \(\delta\)-operator. The ring is \((5,d)\)-adically complete, \(d\) is regular, and
\[
             \varphi(d)=t d^4-5,\qquad \delta(d)=d^4-1\in A^\times.
\]
Also \(A/(d)=\mathbb Z_5\) is torsion-free. These are the [prism hypotheses](https://arxiv.org/abs/1905.08229). Now the linearized map \(F:\varphi^*B\to B\) is precisely \(\operatorname{diag}(1,d^2)\). It is injective, with cokernel \(A/(d^2)\), and an algebra isomorphism after inverting \(d\). This is one effective Frobenius algebra on this **single prism**. It retains the multiplication \(y^2=t\). At \(d=0\) this algebra specializes to the unsplit \(R\), and multiplication by \((1+y)/2\) specializes to the Fibonacci operator in the basis \(1,\phi\). Its generic relative Frobenius is an honest comparison, not an endomorphism of \(R\): \(\varphi(d)\notin(d)\).

The retuning is not conjugacy of the two Frobenius lifts. In the open 5-adic unit disk, the maps \(t^5\) and \(t(t-5)^4\) each have the unique fixed point 0. Their derivatives there are \(0\) and \(5^4\) respectively. A continuous \(\mathbb Z_5\)-algebra coordinate isomorphism intertwining the lifts would give an analytic coordinate conjugacy on that disk and preserve the derivative at the fixed point.

**A sharp failure of descent.** Suppose this algebra, with its involution \(y\mapsto-y\), came from an algebra object in prismatic F-crystals over \(\mathbb Z_5\). The idempotents for the involution split the underlying coefficient object, with a minus line \(L\). Its multiplication from \(L\otimes L\) into the invariant line is nonzero in our prism: it is the coefficient \(t\). There is a prism map to the crystalline prism \((\mathbb Z_5,(5))\) sending \(t\mapsto0,\ d\mapsto-5\), compatible with the maps from the base. There the same multiplication is **zero**, even after inverting 5. Equivalently the minus Frobenius is 25 there and its square cannot map nontrivially into the plus line with Frobenius 1. Evaluation on that prism after inverting 5 is faithful for genuine prismatic F-crystals over \(\mathbb Z_5\): the comparison in [Bhatt–Scholze, Proposition 5.3 and Theorem 5.6](https://people.mpim-bonn.mpg.de/scholze/PrismaticCrystals.pdf#page=16) identifies its scalar extension to \(B_{\rm cris}\) with the scalar extension of the fully faithful crystalline realization. Thus the multiplication would have to vanish globally, contradiction.

This rules out descending the **algebra plus involution**, not descending an unrelated rank-two bundle stripped of that multiplication. An absolute theory cannot simply declare this local model a global coefficient algebra. It needs a type of comparison that allows the contact-multiplication section to have a boundary defect, or a different model that passes this descent test.

### Tame parameter succeeds; the fixed wild monomial chart cannot do the same

At an odd \(p\), the same construction works for \(y^e=t\) when \(e\mid p-1\): take \(d=t-p\), \(\varphi(t)=t d^{p-1}\) and \(y\mapsto d^{(p-1)/e}y\). In the marked basis \(1,y,\ldots,y^{e-1}\), its elementary modification depths are \(j(p-1)/e\). The prism check is identical (\(\delta(d)=d^{p-1}-1\)). This exhibits the division by \(e\) at the correct divisor, not a scalar \(\delta\)-structure on \(\mathbb Z_p[p^{1/e}]\).

By contrast let \(B'=A[y]/(y^5-t)\) on the fixed power-series base \(A=\mathbb Z_5[[t]]\), with any lift on \(A\) sending \(t\) to \(t^5\bmod5\). If a compatible Frobenius lift on \(B'\) exists, it sends \(y\) to \(b\) with \(b^5=\varphi(t)\ne0\) in the base. After extending constants to \(\mathbb Q_5(\zeta_5)\) in the \(t\)-adic Laurent series field, \(y^5=t\) is a cyclic field extension (Eisenstein at \(t\)). Any element whose fifth power lies in the base is a single eigenmonomial \(h y^j\): its ratio to each conjugate is a fifth root of unity, so it belongs to one character line. Comparing the free \(A\)-basis shows \(h\in A\) and the same support statement before extension. Reduction modulo 5 demands \(b\equiv y^5=t\), which has only the scalar basis coefficient, so \(j=0\). The linearized map has rank one and cannot become invertible after inverting \(d\). This is an obstruction for the **fixed wild monomial model**, not a theorem for every deformation of the Dickson quintic. The tame parameter trick does not automatically extend to the requested wild sector.

## 3. The actual golden quintic and its quadratic companion: a two-unit normalization deficit

Let \(E=\mathbb Q_5(z)\) for the shifted root above, and \(L=E(\varpi)\) with \(\varpi^2=5\). This is a degree-ten totally ramified field: the degree and ramification index are divisible by 5 and 2, and at most 10. In the compositum \(v_L(z)=2,\ v_L(\varpi)=5\) for the normalized valuation. Compare the **tensor order**
\[
          S=\mathbb Z_5[z]\otimes_{\mathbb Z_5}\mathbb Z_5[\varpi]
              \subset\mathcal O_L .
\]
The ten basis monomials \(z^i\varpi^j\) with \(0\le i<5,\ 0\le j<2\) have pairwise distinct valuations modulo ten, so sums cannot cancel their leading valuations. To normalize this lattice, divide precisely two of those monomials by 5, \(z^3\varpi\) and \(z^4\varpi\). The normalized monomials have valuations \(0,\ldots,9\), one each, and give a basis of \(\mathcal O_L\) by the same distinct-valuation argument. Thus
\[
 \mathcal O_L/S\cong(\mathbb F_5)^2,\qquad
 (S:\mathcal O_L)=\mathfrak m_L^4 .
\]
The conductor assertion follows from the allowed valuation semigroup \(\langle2,5\rangle\): all depths at least four occur with all allowed coefficients, whereas depths one and three are absent. This sharp index keeps two integral pieces that rational tensoring or using only the sign forgets. Using the inherited quintic discriminant exponent 7 and the quadratic exponent 1, the tensor discriminant exponent is \(2\cdot7+5\cdot1=19\); normalization gives exponent **15**. As a check the degree-two extension over \(E\) is tame, with relative different exponent one. Both readings retain the same field, so they differ in modification data, not in generic splitting valuations.

## 4. The pentagon carries integral depth, not just parenthesis labels

There are two exact pentagon tests available here.

**Repeated quadratic test.** Take four copies of \(R=\mathbb Z_5[y]/(y^2-5)\) and fix the first \(y\). Over the fraction field the other three quadratic variables choose signs. The integral comparison into the eight sign charts \(R^8\) sends a monomial in \(k\) of those variables to \(y^k\) times its sign character. The sign Fourier matrix is unimodular here (2 is a unit). Consequently there is one unchanged channel, three channels with \(R/(y)\), three with \(R/(y^2)\), and one with \(R/(y^3)\) in the normalization quotient. Its exact length over \(R\) is \(3+6+3=12\), and its index over \(\mathbb Z_5\) is \(5^{12}\). The five bracketings act on the same basis of marked monomials, so the Mac Lane pentagon really commutes. Merely using the eight separated sign lines also gives a formally commuting pentagon but **erases** the length 12. On the tuned prism the fourfold tensor Frobenius likewise has weights \(2k\) in multiplicities \(1,4,6,4,1\) on the sixteen monomials; these are exact divisorial weights, not geometric vertex counts.

**Coprime-degree carry test.** For totally ramified monogenic local extensions with pairwise coprime degrees \(d_i\) and uniformizers \(u_i\), their compositum has degree and ramification \(D=\prod_i d_i\). The residue class of \(D\sum_i a_i/d_i\bmod D\) labels a unique basis monomial, \(0\le a_i<d_i\). Its normalized coefficient is
\[
       5^{-\lfloor\sum_i a_i/d_i\rfloor}\prod_i u_i^{a_i}.
\]
The valuation after normalization is the corresponding residue in \([0,D-1]\); distinct residues prove the integral basis statement directly. In any bracketing, carry forward the fractional valuation after subtracting its integer part and retain that integer as an actual factor of 5. The sum of integer carries equals the floor of the full unnormalized sum, by the identity \(\lfloor x+y\rfloor=\lfloor x\rfloor+\lfloor y\rfloor+\lfloor\{x\}+\{y\}\rfloor\). Thus both routes around the four-input pentagon produce the **same normalized element**, not just the same eventual valuation. The total normalization length over \(\mathbb Z_5\) is
\[
              \frac{ (k-1)D-\sum_{i=1}^k D/d_i+1}{2}
\]
for \(k\) inputs, by summing the carries and using all residues once. Twice this length is also the conductor valuation: the largest missing valuation is the largest unnormalized basis valuation minus \(D\), and all deeper coefficients are allowed. For example degrees \(2,3,5,7\) give \(D=210\), length 192 and conductor 384. These arbitrary degrees are a test by ramified fields, not Frobenius-on-one-prism assertions about those fields.

## 5. Neményi's isothermal net is a useful test of what “same frame” means

A concrete quadratic metric in the tuned chart is the normalized trace pairing \(\frac12\operatorname{Tr}_{B/A}(fg)\). In basis \(1,y\) it is \(\operatorname{diag}(1,t)\), and the Frobenius comparison satisfies the exact identity
\[
 F^{\mathsf T}\begin{pmatrix}1&0\\0&t\end{pmatrix}F
        =\begin{pmatrix}1&0\\0&\varphi(t)\end{pmatrix}.
\]
It is an isometry **between the two displayed frames**, not an isometry on the same fixed metric. In a real positive chart one can normalize this Gram matrix using \(t^{-1/2}\); at the golden specialization \(t=5\) that is not an integral chart change, since the determinant has odd valuation. The tensor pentagon respects this pairing on the named basis by elementary multiplication. The division of strength between a chosen regular geometry and amplitudes is exactly what one wants to take from [Neményi's isothermal model](https://doi.org/10.1002/zamm.19330130506), without transferring a real metric to a local field.

The pressure example from the marked atlas is a separate warning: an annulus can have the same local deviator data with a nonzero pressure period, although additive reassociation of the local integrals is perfectly coherent. In the present arithmetic test the floor carry is path-independent and the tensor pentagon closes. The **failure is instead on descent** to another prism, where the multiplication section vanishes. Neither a commuting pentagon nor agreement of local normalized directions addresses that failure.

A reasonable next target is to find a coefficient category in which a contact pairing is a *marked comparison with a controlled divisor*, not a global everywhere-defined algebra multiplication of crystalline objects. The height question would then be to bound a common section of that comparison line. The two-unit tame/wild normalization deficit is small enough to track exactly and big enough to reject any candidate that only records generic splitting.

## Exact small checks (JavaScript function body)

```js
function carry(ds){const D=ds.reduce((a,b)=>a*b,1),A=Array.from({length:D},(_,i)=>i).map(k=>{let v=0;for(const d of ds){v+=(k%d)*(D/d);k=Math.floor(k/d)}return v});
 if(new Set(A.map(x=>x%D)).size!==D)throw Error("nonunique residues");
 return {D,length:A.reduce((s,x)=>s+Math.floor(x/D),0),conductor:Math.max(...A)-D+1}
}
function mul(a,b){let v=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>v[i+j]+=x*y));return v;}
function pow(a,n){let b=[1];while(n--)b=mul(b,a);return b;}
let sh=pow([3,1],5), u=pow([3,1],3);for(let i=0;i<u.length;i++)sh[i]-=5*u[i];sh[0]+=12;sh[1]+=5;
return {shiftedQuintic:sh,pair:carry([2,5]),four:carry([2,3,5,7])};
```
