# Exact integral Laplacian Smith factors of the full Rule30 quotient graph (138)

Manifest only: 000138-permuted-codes-conjecture-false, tree 89c63e65e18411410b9514235bb555cb8d108b06. Independent public graph arithmetic, not source code analysis. [137](https://github.com/eliottcassidy2000/math/commit/230f23ba1fdd7bfd228abaeafd0ba37723934591) compared real determinants. Here we recover the complete integral torsion of the same graph, all prime-power factors, not just the product.

Let G_h be full-layer graph after h series/parallel refinements over m initial loops (m=1 or2), v_h=V_h-1=m(4^h-1)/3, beta_h=E_h-V_h+1=m(2*4^h+1)/3. The critical group K_h is cokernel of a reduced integer Laplacian; initial K_0 trivial. Every invariant factor is a power of two. The exact recurrence is
 K_(h+1) ≅ (Z/2)^(2v_h) × (Z/4)^(beta_h-v_h) × product_(d in Smith(K_h)) Z/(4d).
For h>=1 all v_h invariant factors are nontrivial. Thus all odd-prime reductions are nonsingular; the entire local defect lies over two, with a nontrivial growing height distribution.

## Proof by complementary cut/cycle lattices
For a connected multigraph with loops permitted, use a reduced oriented incidence matrix B. Its integer row lattice Gamma=im B^T is primitive (a spanning tree gives a unit minor); Lambda=ker B is its primitive orthogonal complement in the unimodular edge lattice Z^E. Their discriminant groups coincide: restriction Z^E→Gamma* is surjective because Gamma is primitive, has kernel Lambda, and modding out by Gamma gives Gamma*/Gamma ≅ Z^E/(Gamma+Lambda). Likewise for Lambda. The cut Gram matrix BB^T is the reduced Laplacian. Thus K(G) can also be computed as the Gram cokernel of any integral cycle lattice basis, with trivial Smith entries padded to cycle rank beta.

Subdividing EVERY edge into two serial unit edges preserves the integral cycle lattice via duplicating its coefficient and doubles its Gram matrix. Consequently its cycle-basis Smith factors are the old ones (padded to beta) multiplied by two. The resulting reduced Laplacian has size V+E-1, so add V+E-1-beta=2(V-1) trivial factors. The next operation doubles every subdivided edge in parallel; it simply doubles the whole reduced Laplacian, scaling ALL its Smith entries by two. Hence the displayed recurrence follows, including loops. At h=0 the beta=m trivial cycle factors become m factors4. Future stages are purely 2-primary and all reduced-Laplacian factors nontrivial.

## Closed multiplicities and limiting height law
For j=0,...,h-1, exponent 1+2j has multiplicity 2v_(h-j-1), and exponent 2+2j has multiplicity beta_(h-j-1)-v_(h-j-1). The largest invariant factor is 2^(2h), multiplicity m. For m=1:
- h1: C4
- h2: C2² × C4² × C16
- h3: C2^10 × C4^6 × C8² × C16² × C64.
Order equals 4^v_h as forced independently by the weighted spanning-tree count of 124. As h→infinity, normalized factor multiplicities converge to
 P(exponent=2j+1)=(1/2)4^-j, P(exponent=2j+2)=(1/4)4^-j.
They sum to one and have mean two, agreeing with the determinant budget, but the actual prime-height spectrum is much richer than that mean.

## Exact matrix replay
```python
import sympy as s
from sympy.matrices.normalforms import smith_normal_form
from collections import Counter
for m in [1,2]:
 n=1;E=[(0,0)]*m;K=Counter()
 for h in range(1,4):
  v=n-1;b=len(E)-v;D=Counter({1:2*v,2:b-v})
  for i,c in K.items():D[i+2]+=c
  K=+D;J=[]
  for u,w in E:J +=[(u,n),(u,n),(n,w),(n,w)];n+=1
  E=J;L=s.zeros(n-1)
  for u,w in E:
   if u==w:continue
   if u:L[u-1,u-1]+=1
   if w:L[w-1,w-1]+=1
   if u and w:L[u-1,w-1]-=1;L[w-1,u-1]-=1
  S=smith_normal_form(L,domain=s.ZZ)
  C=Counter(int(abs(S[i,i])).bit_length()-1 for i in range(n-1))
  assert C==K
  print(m,h,C)
```
All six exact Smith checks passed.

Archive roots: [all-chart Smith exchange/tree audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-chart-smith-exchange-span-and-independent-tree-audit.md) connects complementary chart Gram data to one residue tree; [alternating deletion weighted Smith cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-deletion-and-weighted-smith-cycles.md) emphasizes lower losses can change under fixed determinant; [Ferrers Smith jets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-smith-jets-residue-tree.md) likewise distinguishes full integral heights from rank. This concrete graph critical group is a local arithmetic-gluing analogue for the seminar's absolute shtuka work. It has no global shtuka existence implication, no Moore57 conclusion, and is not the central Rule30 prize.
