# The hidden Gram digits are uniform after a sharp shared-parity boundary

2026-12-12 · **PROVED**, complete mixed-characteristic DVR with residue characteristic 2. This refines the [diagonal prolongation test](https://github.com/eliottcassidy2000/math/commit/6c648841fecabceaf54c4639dc56de002dfff7de): instead of counting just its zero residual, we determine the whole joint residual law inside a fixed lower chart.

Let \(O\) have uniformizer \(\pi\), residue field \(k=\mathbb F_q\), and \(2=u\pi^e\) with \(u\) a unit. Let \(B,G\) be symmetric unimodular \(s\times s\) Gram matrices with a fixed exact isometry \(U^T B U=G\). For \(n\ge2e\), choose uniformly among the raw \(n\)-charts solving \(T^T B T\equiv G\bmod\pi^n\) and reducing to \(U\bmod\pi^{n-e}\). Read the diagonal residual
\[
 d_i=\big((T^TBT)_{ii}-G_{ii}\big)/\pi^n\bmod\pi^e.
\]
It depends only on the displayed chart because \(n>e\). It vanishes exactly for charts admitting an infinite lift by the diagonal prolongation theorem.

* If \(n>2e\), the residual vector is exactly uniform on all of \((O/\pi^e)^s\), even after fixing all the off-diagonal tangent digits. Each vector has \(q^{e\binom s2}\) raw charts over the chosen lower chart.
* At \(n=2e\), set \(c_i=(G^{-1})_{ii}\bmod\pi^e\) and \(J=\{i:\bar c_i\ne0\}\). If \(J\) is empty, the same full uniform law holds. Otherwise the residual is uniform on the single trace-parity hyperplane
\[
 \sum_{i\in J}\operatorname{Tr}_{k/\mathbb F_2}
             (\bar c_i\,\bar d_i/\bar u^{\,2})=0.
\]
Each feasible residual then has \(2q^{e\binom s2}\) raw charts over the lower chart. This boundary statement fixes a **genuine** lower chart modulo \(\pi^e\), not an arbitrary raw chart at that level.

For \(\mathbb Z_2[\sqrt 2]\) and two ordinary dot-form ports, above any exact two-digit lower chart the 64 raw fourth-digit charts have 8 equally likely hidden-diagonal vectors, not 16. At the fifth digit the residuals are all 16 equally likely vectors over a fixed genuine third-digit chart. For the alternating hyperbolic reduction there is no shared parity loss at the fourth digit.

## Resolve the missing digits in the tangent matrix

Put \(h=n-e\) and write \(T=U(I+\pi^h G^{-1}S)\) with \(S\) defined modulo \(\pi^e\). Direct multiplication gives
\[
 T^TBT-G=\pi^h(S+S^T)+\pi^{2h}S^TG^{-1}S.
\]
Since \(2h\ge n\), the raw constraint is exactly \(S+S^T=0\bmod\pi^e\). The quotient \(O/\pi^e\) has characteristic two, so \(S\) is symmetric with arbitrary diagonal. The residual recorded above is
\[
 d_i=uS_{ii}+\pi^{\,n-2e}(S^TG^{-1}S)_{ii}\pmod{\pi^e}.
\]
This also shows which data must be retained when the ordinary Gram equation alone looks identical.

If \(n>2e\), fix the off-diagonal entries. The map from the diagonal to the residual is multiplication by the unit \(u\) plus a polynomial map multiplied by \(\pi\). Solving for the diagonal by substitution is a contraction: differences divisible by \(\pi^j\) produce one more common digit on the next substitution, so after \(e\) iterations the desired residual determines exactly one diagonal. That is uniformity of the entire joint law, stronger than the permanent-chart fraction alone.

At \(n=2e\) the cross terms of the quadratic form vanish in \(O/\pi^e\). Hence
\[
 d_i=uS_{ii}+c_i S_{ii}^2+\sum_{j\ne i}c_j S_{ij}^2.
\]
For a nonunit \(c_i\), the first two terms give a bijection by the same contraction. For a unit \(c_i\), the first two terms are additive with kernel exactly \(0,u/c_i\): a nonunit input cannot solve \(t(u+c_it)=0\) unless \(t=0\), and a unit input forces \(u+c_it=0\). Modulo \(\pi\) its image, after scaling by \(\bar c_i/\bar u^2\), is the trace-zero image of \(z+z^2\); the kernel cardinality proves that this is the only restriction, even for the higher digits in \(O/\pi^e\).

A free off-diagonal entry \(S_{ij}\) contributes to the two unit-port traces the *same bit*
\[
 \operatorname{Tr}_{k/\mathbb F_2}
   \big(\bar c_i\bar c_j\,\bar S_{ij}^{\,2}/\bar u^{\,2}\big).
\]
For \(i,j\in J\) this can be chosen freely. With a nonunit port there is no trace contribution to a unit port. Thus the off-diagonal entries generate precisely the even-degree vectors of the complete graph on \(J\); for zero or one unit port the same description gives its correct trivial boundary map. The residual map is additive on a finite group over \(\mathbb F_2\), so all its fibers on the specified image are equal. This proves the exact counts.

## Matrix dictionary and independent archive draws

* The objects are a local Gram pair, an exact lower chart and its raw higher charts. A move sets one symmetric off-diagonal entry; at the critical digit its recorded two-port influence is exactly an incidence column over \(\mathbb F_2\). The actual sidecar is the weighted trace of a hidden column norm. Moving past \(n=2e\) makes the quadratic term contracting, so the incidence obstruction disappears. These are local lifting statements, not a global descent or an absolute shtuka.
* [Braid transfer lift](https://github.com/eliottcassidy2000/math/commit/1d4618e2f37e6643b2d2ea981f8b352c77b378d1): a next digit can retain a constraint invisible to a displayed matrix. Here the exact threshold is \(n=2e\), and the test is on the joint residuals.
* [Tournament Fourier energy](https://github.com/eliottcassidy2000/math/commit/ec7f20c0e09a9e4658e254f333322b69ece50339): distinguish a characteristic-vector channel from the off-diagonal choices. Here \(\bar c_i\) selects the unit ports, and the incidence map acts only on those traces.
* [Octahedral palette](https://github.com/eliottcassidy2000/math/commit/47632df62c399a2764ca4fb5c505238ae966a130): enumerate marked choices before taking a symmetry quotient. The counts here are per marked lower chart, not counts of unmarked lattices.

### Exact two-port replay

Arithmetic in \(O/\pi^2\) for \(\pi^2=2\), with entries \(a+b\pi\). The output records the number of distinct residuals, the nonzero fiber sizes, and the number with zero residual. The three cases are ordinary boundary, alternating boundary, and ordinary stable.

~~~js
// O/(pi^2) for pi^2=2, represented by a+b*pi, with addition XOR.
const mul=(a,b)=>((a&1)*(b&1))|((((a&1)*(b>>1))^((a>>1)*(b&1)))<<1);
const square=a=>mul(a,a);
function audit(G,stable){
 const map=Array(16).fill(0);
 for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let w=0;w<4;w++){
  const S=[[x,w],[w,y]],d=[x,y];
  for(let i=0;i<2;i++){
   let quad=0;for(let j=0;j<2;j++)quad^=mul(G[j],square(S[j][i]));
   d[i]^=stable?mul(2,quad):quad;
  }
  map[d[0]+4*d[1]]++;
 }
 return [map.filter(Boolean).length,[...new Set(map.filter(Boolean))],map[0]];
}
return [audit([1,1],false),audit([0,0],false),audit([1,1],true)];
~~~
