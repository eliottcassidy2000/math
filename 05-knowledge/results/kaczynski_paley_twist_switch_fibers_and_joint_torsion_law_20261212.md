# Switch parity, twist, and the joint Paley halving law

Use the [root-free Paley Kummer form](kaczynski_paley_hyperelliptic_four_rank_marked_card_and_limit_20261212.md) \(B=u^\top A^\top v\) on even subsets modulo complement, with standard alternating form \(\omega\). [Euler reads marked Frobenius mod 4](euler_paley_even_card_laplacian_full_marked_frobenius_mod4_20261212.md) and [Hadamard reads the whole even-extension tower from base and twist](hadamard_paley_quadratic_eight_torsion_and_two_adic_tower_20261212.md). Here there are exact switching fibers, and the pair of halving ranks has different limiting laws in the graph and tournament decks.

## Exactly what switching forgets

For a switch across a vertex cut represented by a binary vector s, the change of the row-completed matrix is
\[
 A'-A=s\mathbf1^\top+\mathbf1s^\top+(\mathbf1^\top s)I.
\]
In fact the off-diagonal change is \(s_i+s_j\), and the new diagonal is forced by row sum zero. Restricting to even subsets gives \(B'=B+|s|\omega\), with cardinality taken modulo two. A global graph complement or tournament reversal changes A by \(J\) (including the diagonal) and does not change B. Thus even switches fix every marked direction, whereas an **odd switch changes the form exactly as the quadratic twist**, since for \(F=I+2T\pmod4\), the twist replaces T by T+I. A switched combinatorial card need not itself be physically realizable over the same field; the statement is the equality of its marked form with that of the twist.

These are exactly the fibers on labeled abstract cards. On \(n=2g+2\ge4\) labels the difference space consists of symmetric row-sum-zero matrices. Its restriction surjects onto the symmetric forms on V, so the kernel has dimension \(n(n-1)/2-(n-2)(n-1)/2=n-1\). Even cuts modulo complement have dimension \(n-2\), and global complement/reversal contributes a further independent bit because the full complete graph is not a cut (restrict to any triangle). Hence two cards have the same B iff they differ by an even cut switch and possibly global complement/reversal. The analogous fibers modulo twist allow any switch. This is exact on the same vertex labels, not a statement about unmarked isomorphism classes.

## The pair of base and twist 4-ranks

Write \(T=\omega^{-1}B\), and \(R_0=\dim\ker T,\ R_1=\dim\ker(T+I)\). In a tournament, \(T^*=T+I\) for the symplectic adjoint, so **\(R_0=R_1\)** on every card. The limiting distribution of the pair is diagonal, with the one-coordinate law from the original rank theorem.

For a graph, T is symplectically self-adjoint. The joint binomial moments of \(R_0,R_1\) have a closed count. Put \(d=2g\). Let \(a,b\ge0\) with \(a+b\le d\). For \(W_0\) of dimension a and \(W_1\) of dimension b to lie in the two kernels, they must be disjoint and orthogonal to one another. These conditions suffice for consistency: prescribe \(B(-,W_0)=0\) and \(B(-,W_1)=\omega(-,W_1)\); the two prescriptions agree with symmetry on their common domain. Once consistent, these equations have codimension \(d(a+b)-\binom{a+b}{2}\) among symmetric forms, since their differences are precisely symmetric forms on \(V/(W_0+W_1)\). The form B is uniformly symmetric for the abstract graph deck.

If \(c=\dim(W_0\cap W_0^\perp)\), the number of allowed \(W_1\) is
\[
 2^{cb}{d-a-c\brack b}_2.
\]
Indeed, inside \(W_0^\perp\) a disjoint \(W_1\) must avoid the c-dimensional radical of \(W_0\); its projected subspace has that Gaussian count and \(2^{cb}\) possible lifts. The number of \(W_0\) with this c is the number of isotropic c-subspaces times the number of nondegenerate \((a-c)\)-subspaces in a symplectic space of dimension \(d-2c\). For even \(a-c\), the latter is
\[
 |\operatorname{Sp}_{d-2c}|/(|\operatorname{Sp}_{a-c}|\cdot|\operatorname{Sp}_{d-a-c}|);
\]
otherwise it is zero. This follows by extending symplectic bases on the subspace and its perpendicular. Summing the pair count over c and multiplying by \(2^{-d(a+b)+\binom{a+b}{2}}\) gives the exact moment \(\mathbb E[{R_0\brack a}_2{R_1\brack b}_2]\). Joint inversion can be applied in each coordinate.

For fixed a,b at large d the lift count is asymptotic to \({d-a\brack b}_2\), uniformly over \(0\le c\le a\). Hence the moments converge to the **product** of the one-coordinate symmetric-matrix limiting moments. To justify inversion, the exact pair count is at most \({d\brack a}_2{d-a\brack b}_2\), so the moments are bounded by the product of the limiting moment bounds \(2^{-a(a+1)/2}/Q_a\) and \(2^{-b(b+1)/2}/Q_b\), where \(Q_j=\prod_{i=1}^j(1-2^{-i})\). The two inversion tails are dominated by a constant times \(2^{-a-b}\) for fixed output ranks. Thus on the Paley graph side the two ranks become **independent** symmetric-nullity laws in the growing-genus deck, under the same \(O(n2^n/\sqrt q)\) comparison as before. On the tournament side there is perfect dependence instead.

## Quadratic extension consequence

Writing \(F=I+2\widetilde T\) on the 2-adic Tate module, for degree \(2^e\) times an odd number with \(e\ge1\) one has
\[
 F^{\,2^e\,\mathrm{odd}}\equiv I+2^{e+1}(T+T^2)\pmod{2^{e+2}}.
\]
First square, then repeat squaring from a matrix already congruent to I mod 4; an odd power does not change the last binary mark. The kernel at that next torsion layer has dimension \(R_0+R_1\), since x and x+1 are coprime. In particular rational 8-torsion over the quadratic extension is \(C_8^{R_0+R_1}\times C_4^{d-R_0-R_1}\) as a subgroup of full level-8 torsion. The next-layer rank in growing genus is therefore **twice one nullity** on the tournament side, and a **sum of two independent nullities** on the graph side. This is consistent with, and much less than, Hadamard's base-and-twist Smith theorem at all levels; the new part here is the joint statistical law and exact cut-switch fibers.

The two F23 six-cards with identical full Frobenius polynomial from the earlier note have respectively \(C_8^2\times C_4^2\) and \(C_8^4\) as rational level-8 torsion after quadratic extension, without a point-count distinction in any extension.

## Six-point replay

The following gives the joint histogram at genus two, enumerating all 32,768 labeled graphs. The first row is 6144,5760,1920,480,32; the diagonal begins 6144,5760,640. Projective branch signs are used as fixed marks; neither this nor any of the limiting laws is a global height calculation.

```js
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
function rank(V){V=V.slice();let k=0;for(let j=0;j<30&&k<V.length;j++){const i=V.findIndex((x,i)=>i>=k&&((x>>j)&1));if(i<0)continue;[V[i],V[k]]=[V[k],V[i]];for(let h=k+1;h<V.length;h++)if((V[h]>>j)&1)V[h]^=V[k];k++;}return k;}
function model(A,shift=0){
 const n=A.length,m=n-2,cols=[];
 for(let i=0;i<m;i++){let row=0;for(let j=0;j<m;j++){
  const x=((A[j]>>i)^(A[j]>>(n-1))^(A[n-1]>>i)^(A[n-1]>>(n-1)))&1;row|=(x^(shift&&i!==j?1:0))<<j;
 }cols.push(row);}
 return m-rank(cols);
}
function pairCount(A){
 const n=A.length,full=(1<<n)-1;let cnt=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const s=full^(1<<i)^(1<<j),z=(A[i]^A[j])&s;
  if((z===0||z===s)&&((pop(A[i]&s)&1)===+(z===0)))cnt++;
 }return cnt;
}
function board(n,eps,get){
 const A=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const k=get(i,j);A[i]|=k<<j;A[j]|=(k^eps)<<i;}
 return A.map((x,i)=>x|((pop(x)&1)<<i));
}
const hist=Array.from({length:5},()=>Array(5).fill(0));
for(let k=0;k<32768;k++){
 let j=0;const A=board(6,0,()=> (k>>j++)&1),r=model(A);
 const r1=model(A,1);
 hist[r][r1]++;
}

console.log(hist);

```
