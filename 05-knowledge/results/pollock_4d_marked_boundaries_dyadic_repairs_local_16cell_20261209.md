# Pollock in four dimensions: exact boundary lifts, a 16-cell local theorem, and dyadic repair

**PROVED:** positive marked 4D models exactly equivalent to the five-tetrahedral and seven-octahedral questions; the exact local additive order **10** of the 16-cell sequence, versus a global witness requiring **11**; and quantitatively counted families of constructive five- and seven-term cubic representations. **OPEN here:** the two unrestricted cubic conjectures and the global 16-cell upper bound of 11.

**Scope and inheritance.** [Brady](https://arxiv.org/abs/1509.04316) proves the seven-octahedral eventual bound with an effective, very large threshold. [Basak–Dong–Saettone–Zaharescu](https://doi.org/10.1093/imrn/rnaf180) prove the corrected optimal global icosahedral and dodecahedral budgets 15 and 22; cubes have the classical sharp budget 9. The higher-dimensional sequence problem is Kim's; [Dong–Nguyen–Zaharescu](https://link.springer.com/article/10.1007/s00025-025-02498-z#Sec1) give an eventual 17-term bound in degree four, not the small conjectured global budgets. Inside the repo this follows the [five-site Clebsch chart](pollock_five_clebsch_and_defect_20261126/README.md), the [maximal affine pairing theorem](petersen_pollock_cancellation_and_fermat_tape_20261208.md), the [opposite-center repair](pollock_dual_solids_eight_bridge_20261203/README.md), and the [five-term cutoff target](pollock_five_uniform_cutoff_minor_mass_center_limits_20261209.md). The [carry versus odd-prime axes](carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md) motivate proving a full local theorem, not stopping at a search modulo a few powers.

## 1. What the 4D solids have to remember

Use \(F(n)=(n^3-n)/6=T_{n-1}\), \(O(n)=(2n^3+n)/3\). There are two literal, positive shell models.

**4-simplex.** Take the nonnegative integral 5-tuples of sum \(n\ge1\) on the boundary of the 4-simplex (at least one zero coordinate), with the cyclic \(C_5\) action. Remove the marked pentagonal polygon in its 1-skeleton: all lattice points supported on a vertex or one of the five consecutive edges. The action is free on the boundary, since a fixed tuple for a nonidentity rotation has all five entries equal. The boundary count is \(\binom{n+4}{4}-\binom{n-1}{4}\), using zero for the small binomials. The marked polygon has \(5n\) points. The remaining number of orbits is
\[
       \tfrac15\!\left(\binom{n+4}{4}-\binom{n-1}{4}\right)-n=F(n).
\]
Thus the exact five-summand conjecture is an additive-basis question about these marked quotient boundaries. The simpler one-facet model is the first difference of \(P_4(n)=\binom{n+3}{4}\): \(P_4(n)-P_4(n-1)=T_n\) for \(n\ge1\).

**4-cross-polytope.** Take the integer Manhattan sphere \(\|x\|_1=n\) in \(\mathbb Z^4\), delete the shell in the marked plane \(x_3=x_4=0\), and quotient by the simultaneous quarter-turn on the two coordinate planes. It acts freely off zero. The sphere has \((8n^3+16n)/3\) points, as follows by expanding \(((1+z)/(1-z))^4\); the deleted planar shell has \(4n\). The remaining number of orbits is exactly \(O(n)\). Equivalently if \(H_d(n)\) counts \(\|x\|_1\le n-1\) with \(\|x\|_1\equiv n-1\bmod2\), and \(H_d(0)=0\), then
\[
       O(n)=\frac{H_4(n+1)-H_4(n-1)}4-n,\qquad n\ge1.
\]
The symmetric two-step difference selects exactly the sphere; \(H_4(n)=n^2(n^2+2)/3\) is the standard 16-cell number. So the seven-summand question is equivalent to sums of seven marked shell-orbit counts, **not** to seven full 16-cell numbers.

For any \(d\ge4\), an iterated lattice pyramid realizes the same sliced question in dimension \(d\): for an integral polytope \(Q\), \(L_{\operatorname{Pyr}Q}(n)=\sum_{j=0}^n L_Q(j)\) by horizontal slicing, so \(d-4\) differences undo \(d-4\) pyramids. The seam subtraction and \(C_4/C_5\) action can be carried in the original slice, with trivial action on the new coordinates. This is a dimension-raising device with unchanged budget precisely because it keeps the slice. Conversely using the entire \(d\)-dimensional count changes the polynomial degree and asks a different question.

## 2. The 16-cell has exact local order ten

Let \(H(n)=n^2(n^2+2)/3\). **Every target modulo every positive integer is a sum of ten 16-cell numbers, but nine cannot suffice.** This is a full local result, not an empirical lower bound on a few moduli.

Modulo 32 the image is exactly \(\{0,1,8\}\): odd \(n\) gives 1, \(n\equiv2\bmod4\) gives 8, and \(4\mid n\) gives zero. Thus 31 needs seven 1s and three 8s, or more than ten terms. For the matching 2-adic upper bound:
- \(H(1+4t)=1+32(t+4t^2+8t^3+8t^4)/3\) ranges over \(1+32\mathbb Z_2\), by the permutation and unit derivative modulo 2 of the quotient.
- \(H(4t)=32(t^2+8t^4)/3\) ranges over \(32/3\) times the 2-adic squares. In one direction \(1+8t^2\) is a square. Conversely solve \(v+8v^2=q^2\) uniquely in \(\mathbb Z_2\). If \(q\ne0\), then \(v/q^2=(1+8v)^{-1}\in1+8\mathbb Z_2\), hence \(v=t^2\); the zero case is immediate.
- Write a target residue \(w+8e\bmod32\), \(0\le w\le7,\ 0\le e\le3\). If \(w>0\), use \(w\) ones and \(e\) eights and vary one of the ones through \(1+32\mathbb Z_2\). If \(w=0,e>0\), use eight ones and \(e-1\) eights, and vary one of the ones. If the target is zero modulo 32, use the four-square theorem in \(\mathbb Z_2\) on \(3N/32\) (or take the finite congruences from Lagrange and use compactness), then use the \(4t\) branch. Each case costs at most ten.

At 3, \(H(1+3t)\) as an integer-valued polynomial in \(t\) reduces to an affine permutation with slope 8 and has unit derivative, so it covers \(\mathbb Z_3\). For \(p\ge5\), the quartic image has at least \(\lceil p/4\rceil\) residues. Its fourfold sum covers when \(p\equiv1\bmod4\); the fivefold sum covers when \(p\equiv3\bmod4,\ p\ge11\), by Cauchy–Davenport. At 7 the image contains \(0,1,5\) and three sums suffice. Fix an additional index 1 (derivative \(8/3\ne0\bmod p\)) for Hensel lifting. Pad to ten before CRT; at 3 use one extra digit on the input if necessary to account for the denominator. This also produces positive input representatives for every finite modulus. The distinction is now sharp: the explicit **integer** 352 needs eleven 16-cell summands (finite computation below), while every local target lifts at cost ten. The still-needed global step cannot be a missing residue class.

## 3. The first 4D lower witnesses and a bound in every simplex dimension

Using the standard polytope polynomials (the [4D paper](https://link.springer.com/article/10.1007/s00025-025-02498-z#Sec1) gives the final three), exact dynamic programming through 120000 yields the following lower witnesses for Kim's conjectured budgets. The replay computes the actual minimum, not only one representation.

| Polychoron | first witness at the checked maximum | minimum cost there |
|---|---:|---:|
| 5-cell | 64 | 8 |
| 16-cell | 352 | 11 |
| tesseract | 79 | 19 |
| 24-cell | 143 | 28 |
| 600-cell | 839 | 125 |
| 120-cell | 4799 | 606 |

The last three are already forced by the first two atoms: \(143=5\cdot24+23<153\), \(839=6\cdot120+119<947\), \(4799=7\cdot600+599<4983\). If the only atoms allowed below the target are \(1\) and \(q\), taking the maximum available number of \(q\)'s plainly minimizes cost. In dimension \(d\) the simplex atoms begin with \(1,d+1,(d+1)(d+2)/2\). Take the target \((d+1)\lfloor (d+2)/2\rfloor-1\), strictly below the third. It requires \(d+\lfloor d/2\rfloor\) summands. Hence a direct extension with just “dimension plus two” is already false for the simplex once \(d\ge6\), even without estimates at large heights. These lower witnesses do not compete with the eventual bounds: the same family may have very different global and eventual orders.

## 4. A constructive finite-dimensional test with quantified yield

The equal-center charts are best used as **conditional decoders**, not searched blindly as universal selectors. The analogous 4D requirement would retain the center at a marked section and the leftover quotient at a slice. The two cubic cases have different outcomes because the seven-term chart has **three** independent quadratic directions, while the five-term chart has only **two**.

**Seven octahedra.** Fix \(c=2^k\). Write
\[
          N=6O(c)+O(t)+4c R,\qquad 0\le t<4c .
\]
The singleton is uniquely determined by \(N\bmod4c\), because \(3(O(t)-O(u))/(t-u)=1+2(t^2+tu+u^2)\) is odd. Decode \(R\) after selecting \(t\). If \(0\le R\le c^2\) and \(R\) is a sum of three squares, each \(x_i\) has \(|x_i|\le c\). Use the three pairs \(O(c\pm x_i)\) and the singleton. All are nonnegative and zero terms are omitted. This follows from \(O(c+x)+O(c-x)=2O(c)+4cx^2\). The [Gauss–Legendre theorem](https://isa-afp.org/entries/Three_Squares.html) gives an exact check on \(R\). It also gives \(5Y/6+O(\log(2+Y))\) successes up to \(Y\) by summing the disjoint forbidden classes \(4^a(8b+7)\).

Restrict to \(N\le8c^3\) to make the output shells disjoint over dyadic \(c\). For \(y=t/c\), the maximum \(R/c^2\) is asymptotically \((1-y^3/6)_+\), uniformly up to an \(O(c^{-2})\) perturbation before integer rounding. Since all \((t,R)\) give distinct targets, the resulting explicit family in a shell has size
\[
 \frac56 c^3\int_0^{6^{1/3}}(1-y^3/6)\,dy+O(c^2)
                  =\frac58\,6^{1/3}c^3+O(c^2).
\]
Geometric summation gives a lower density of at least \(5\,6^{1/3}/448>0.02\) across **all** cutoffs for this single, elementary, uniform seven-term recipe: for \(c\) largest with \(8c^3\le X\), all shells through \(c\) count, while \(X<64c^3\). At \(X=8c^3\) its supported density tends to \(5\,6^{1/3}/56\). These are densities of this explicitly decoded set, not improvements to the established eventual theorem.

**Five tetrahedra.** With \(c=2^k\), use
\[
       N=4F(c)+F(2u)+cR,\qquad 0\le u<c,\quad 0\le R\le(c-1)^2 .
\]
The singleton \(F(2u)=(4u^3-u)/3\) again permutes residues modulo \(c\). If \(R=x^2+y^2\), the two pairs \(F(c\pm x)\), \(F(c\pm y)\) are allowed by the cap, and one singleton completes the representation. This gives exactly
\[
       c\,B_2((c-1)^2)\ \sim\
       K_{\rm LR}\,c^3/\sqrt{2\log c}
\]
distinct targets in the normalized chart, where \(B_2\) counts nonnegative integers representable by two squares and \(K_{\rm LR}\) is the [Landau–Ramanujan constant](https://arxiv.org/abs/2409.03428). The shells are disjoint eventually: the upper end is \(3c^3+O(c^2)\) and the next lower end is \(16c^3/3+O(c)\). Across all dyadic charts this proves a constructive \(\Theta(X/\sqrt{\log X})\) count. The arithmetic failure of the planar norm to fill its windows is now an exact **yield**, not just a density-zero warning. The inherited five-term results for almost all targets use a different, independent-slot construction; this gives a much simpler witness when the matching quotient is available.

**Next proof target.** To move toward all targets, the additional choice should act on the quadratic residual without spending a term: for octahedra this means a second admissible center profile whose residue decoder overlaps the gaps of the dyadic chart, continuing to retain the same cube bound. For tetrahedra it means supplying the missing relational information while the two-square slice is being selected, e.g. moving the index total as in the five-slot mixed-phase chart. Treating the 4D boundary as a full 4D volume, or declaring a local solvability test to be a global one, would remove precisely the data that the constructions above use.

## Replay

~~~js
const B=(n,k)=>{if(n<k)return 0;let u=1;for(let j=1;j<=k;j++)u=u*(n-j+1)/j;return u};
const C=(d,n)=>{let s=0;for(let j=0;j<d;j++)s+=B(d-1,j)*B(n+d-1-j,d);return s;};
const f=[
 ["5",8,n=>B(n+3,4)],
 ["16",11,n=>C(4,n)],
 ["8",19,n=>n**4],
 ["24",28,n=>n*n*(3*n*n-4*n+2)],
 ["600",125,n=>n*(145*n**3-280*n*n+179*n-38)/6],
 ["120",606,n=>n*(261*n**3-504*n*n+283*n-38)/2]
];
// First heights forcing the proposed budgets, and finite maximum.
function minDP(fn,cut){
 const atoms=[];for(let n=1;fn(n)<=cut;n++)atoms.push(fn(n));
 let A=new Uint16Array(cut+1), best=0,first=0;
 for(let n=1;n<=cut;n++){let k=65535;for(const d of atoms){if(d>n)break;if(A[n-d]<k)k=A[n-d];} A[n]=k+1;
 if(A[n]>best){best=A[n];first=n;}}
 return {A,best,first,atoms};
}

const assert=(b,m)=>{if(!b)throw Error(m);};
const T=n=>n*(n+1)*(n+2)/6,F=x=>(x*x*x-x)/6,O=x=>(2*x*x*x+x)/3;
const shell=(d,n)=>{
 if(!n)return 1;
 let x=0;
 for(let j=1;j<=d;j++)x+=B(d,j)*(2**j)*B(n-1,j-1);
 return x;
};
for(let d=3;d<=10;d++)for(let n=1;n<=50;n++)
 assert(C(d,n+1)-C(d,n-1)===shell(d,n),"parity cross shell");
for(let n=1;n<=100;n++){
 assert(B(n+3,4)-B(n+2,4)===T(n),"simplex first difference");
 assert((B(n+4,4)-B(n-1,4))/5-n===F(n),"simplex orbit count");
 assert((shell(4,n)-4*n)/4===O(n),"cross orbit count");
}
const w=[64,352,79,143,839,4799];
for(let i=0;i<f.length;i++){
 const [sym,k,fn]=f[i],{A,best,first}=minDP(fn,120000);
 assert(best===k&&first===w[i]&&A[w[i]]===k,"four-dimensional finite witness "+sym);
}
for(let n=2;n<=128;n*=2){
 const S=new Set(), U=new Set();
 for(let t=0;t<4*n;t++)S.add(O(t)%(4*n));
 for(let j=0;j<n;j++)U.add(F(2*j)%n);
 assert(S.size===4*n&&U.size===n,"dyadic singleton permutation");
 for(let x=0;x<=n;x++){
  assert(O(n+x)+O(n-x)-2*O(n)===4*n*x*x,"octa pair");
  assert(F(n+x)+F(n-x)-2*F(n)===n*x*x,"tetra pair");
 }
}
console.log("4D shells, six finite lower witnesses, and dyadic repair maps checked");
~~~
