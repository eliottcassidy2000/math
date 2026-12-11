# A honeycomb switch Pfaffian reads the skeleton's 2-torsion

For a finite translation cover of the cubic honeycomb, the branch-flip budget can forget the period lattice even when the critical group remembers it. The exact bridge is an identity over the binary group algebra: the paired-incidence matrix for one-sided switches is the Schur complement of the unflipped graph's Laplacian. In characteristic three a different readout appears: an affine line section of the character torus, with a one-digit Frobenius lift that determines the **whole** prime-to-index Sylow subgroup.

## Setup and results

Let \(G=\mathbf Z^2/\Lambda\), \(F=|G|\), and let \(a,b\) be the standard generator images. The skeleton \(H\) has one \(A_i\), one \(B_i\) per \(i\in G\), and three labelled edges from \(A_i\) to \(B_i,B_{i+a},B_{i+b}\). Keep all three edges even if shifts coincide. It is connected since \(a,b\) generate. Its critical group \(C(H)\) is the torsion of the integral Laplacian cokernel, in the convention of [Lorenzini](https://arxiv.org/abs/math/9903206). These are invariants of the **unsubdivided** skeleton, not of the switched radial graph or its lattice realization.

* For every \(F\), the binary dimension of \(C(H)/2C(H)\) is the binary nullity of the one-sided switch matrix minus one. For odd \(F\), the 2-primary subgroup is elementary of rank
  \[
       [G:\langle a\rangle]+[G:\langle b\rangle]+[G:\langle a-b\rangle]-3.
  \]
  In particular it is zero exactly when all three differences generate. The signed one-root forest census in odd index is nonzero exactly in that case, and then has magnitude \(F\).
* For \(3\nmid F\), put \(S=\#\{(x,y)\in\widehat G(\overline{\mathbf F}_3):1+x+y=0\}\). Here \((x,y)\) denotes the values on \(a,b\), not a choice of eigenbasis. The 3-primary subgroup is elementary of rank \(2S-1\).
* For arbitrary \(F\), put the period lattice in form \((m,0),(s,n)\), with \(m,n>0,\ 0\le s<m\). The **rank**, not the exponent, of the 3-primary group is
  \[
    2\deg\gcd_{\mathbf F_3[X]}(X^m-1,\,X^s(-1-X)^n-1)-1.
  \]
  Multiplicities matter when \(3\mid F\). For example, on the \(3^j\times3^j\) square torus the rank is \(2\cdot3^j-1\).

## The binary switch identity

Use translation operators \(X,Y\) on \(\mathbf Z^G\), and write \(*\) for transpose, sending \(X,Y\) to their inverses. Put \(P=1+X+Y\). In one Fourier convention the blocks of the Laplacian are \(3,-P,-P^*,3\); swapping which sheet comes first changes nothing. Pair the two columns \((X-1)e_i,(Y-1)e_i\) from each retained star. The alternating matrix formed by summing the wedges of these pairs is
\[
 K=(X-1)(Y^{-1}-1)-(Y-1)(X^{-1}-1)
   =\frac{(X-1)(Y-1)(Y-X)}{XY}.
\]
Reversing the orientation convention reverses the overall sign or globally inverts the translations. This is the paired-incidence matrix used for the one-part signed switch census; compare [Riemann's marked two-root case](riemann_even_cyclic_honeycomb_pfaffian_two_root_parity_20261211.md). The scalar determinant identity is integral:
\[
 9-PP^*=8-\frac{(X+1)(Y+1)(X+Y)}{XY}.
\]
Modulo 2 this equals \(K\), and the unit diagonal block \(3I\) makes the equivalence a literal Schur complement on the whole group algebra. Since the connected Laplacian cokernel has one free generator, subtract one from the nullity. This proof does **not** require separability. For instance in the cyclic progression model \(G=C_F,\ (a,b)=(1,-1)\), the operator reduces modulo 2 to a unit times \((X-1)^4\). Its binary rank contribution is \(\min(4,2^{v_2(F)})-1\). This separates the arithmetic vanishing of a rooted Pfaffian modulo 2 from the existence of unsigned optimal switches.

For odd \(F\), use a finite unramified extension of \(\mathbf Z_2\) containing the roots of unity of order dividing the group exponent. Fourier inversion divides by \(F\), a unit, so it gives an integral direct sum of two-by-two blocks; extending unramified coefficients preserves each Smith valuation with its multiplicity. At a nontrivial residual character, at most one of \(x=1,\ y=1,\ x=y\) holds. Reduction on these roots is injective, so the corresponding numerator factor \(X+1,Y+1,X+Y\) has valuation exactly one, and the other two are units. Thus \(9-PP^*\) has valuation exactly one there; away from the three sets it is a unit. At the trivial character the block gives a free summand and no 2-torsion. Counting the three annihilators, which meet only at the trivial character, gives the claimed rank.

For the signed switch census when \(F\) is odd, the same factorization of \(K\) over \(\mathbf C\) shows it has only its constant kernel iff the three differences generate. Otherwise every one-root Pfaffian is zero. In the one-kernel case, each nontrivial Fourier product of one factor has magnitude \(F\), as that generator takes all \(F\)-th roots once. The principal cofactor of \(K\) is the nonzero eigenvalue product divided by \(F\) (the constant unit kernel vector has every squared entry \(1/F\)). Thus the absolute Pfaffian is \(F\). Expanding its wedge product selects full incidence pairs, each nonzero rooted tree determinant contributing a sign. So absence of skeleton 2-torsion is equivalent to a nonzero signed one-root count at odd index, not to existence of an optimal switch set. The even-index rank identity need not imply that odd-index equivalence.

## The characteristic-three line and its lift

Modulo 3 the diagonal blocks disappear, so the full nullity is twice \(\dim \ker P\); transpose has the same rank. For finite \(G\) the kernel and cokernel dimensions of multiplication by \(P\) agree. Write that cokernel as
\[
 \mathbf F_3[X^{\pm1},Y^{\pm1}]/(X^m-1,X^sY^n-1,1+X+Y).
\]
Eliminate \(Y=-1-X\). Neither 0 nor \(-1\) can satisfy both resulting equations (at \(-1\) the second polynomial is \(-1\)), so localizing the coordinate ring loses nothing. The one-variable gcd gives precisely its dimension. On a \(3^j\times3^j\) square, the two equations share exactly the root \(1\) with multiplicity \(3^j\).

For \(3\nmid F\), use integral Fourier over an unramified extension of \(\mathbf Z_3\) with Frobenius \(\sigma\). The *only* character at which both \(P\) and \(P^*\) vanish mod 3 is the trivial one: subtract \(1+x+y=0\) from \(xy+x+y=0\), giving \(xy=1\), and then \((x-1)^2=0\). At the trivial block the finite factor is exactly 3. For the other characters on the line, let \(U,V\) be the unit root-of-unity lifts. The identity
\[
 \sigma(1+U+V)-3UV
 = (1+U+V)(1+U^2+V^2-U-V-UV)
\]
has right side divisible by \(9\): its first factor is zero mod 3, and its second factor reduces to \((1+U+V)^2\). Since \(UV\) is a unit, \(v_3(P)=1\) there; inversion proves the same for \(P^*\) on its locus. The opposite off-diagonal entry in each such nontrivial block is a unit and \(9-PP^*\) has valuation one. The two loci each have \(S-1\) other points and are disjoint off the identity. This proves all primary factors are 3, not higher powers.

## What the two reads distinguish

The [branch-flip criterion](hadamard_honeycomb_arbitrary_branch_flip_radial_dictionary_20261211.md) sees residual cycles; see the [all-cover budget and marked domino law](kaczynski_honeycomb_all_cover_flip_budget_and_domino_faces_20261211.md) for the attained minimum. In the two matched-size comparisons below the shift cosets are distinct and both covers in each pair have the same optimal flip budget. The skeleton chip-firing invariants differ:

| \(F\) | cover and shifts | optimal flips | primary skeleton group |
|---:|---|---:|---|
| 9 | \(C_3^2\), coordinate generators | 5 | \(C_2^6\) at 2 |
| 9 | \(C_9\), shifts \(0,1,2\) | 5 | trivial at 2 |
| 64 | \(C_8^2\), coordinate generators | 33 | \(C_3^{13}\) at 3 |
| 64 | \(C_{64}\), shifts \(0,1,2\) | 33 | \(C_3\) at 3 |

For the last pair, \(C_{q-1}^2\) with \(q=3^j\) has exactly \(q-2\) line points (choose \(x\) excluding \(0,-1\)), while \(y=x^2\) reduces the line to \((x-1)^2=0\). The distinction grows in this family. The bridge is to a finite abelian character table and integral Smith layers, in the same sense that the [Paley tournament quotient](tournament_dictionary_paley_elliptic_trace_quotient_smith_powers_20261211.md) keeps more information than a characteristic-zero count. The present operator is *not* a tournament adjacency or Hamiltonian operator. The comparison does not assert an isomorphism between flip sets, recover a geometry from the critical group, or carry the skeleton's Smith factors through subdivision. At bad index the higher 2- and 3-primary factors are a separate question.

## Exact replay

The independent check builds the two-part integer Laplacian, eliminates unit pivots modulo \(p^2\), and measures the rank of the remaining matrix divided by \(p\). In the prime-to-index cases the latter rank equals the total number of nonunit torsion factors, checking there are no factors divisible by \(p^2\). In the bad-index 3-primary cases only first-layer rank is predicted; for example the \(9\times9\) square has 17 primary factors but only six of exact valuation one. This is 1,412 small quotient/prime checks plus five controls.

```js
const mod=(x,n)=>((x%n)+n)%n;
const mul=(a,b,p)=>{const r=Array(a.length+b.length-1).fill(0); for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=mod(r[i+j]+a[i]*b[j],p); return r;};
const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
function gcd(a,b){while(b.length){let r=[...a]; while(r.length>=b.length) {let z=mod(r.at(-1)*b.at(-1),3), j=r.length-b.length; for(let i=0;i<b.length;i++)r[i+j]=mod(r[i+j]-z*b[i],3);trim(r);} [a,b]=[b,r];}return a;}
function formula3(m,n,s){const a=Array(m+1).fill(0);a[0]=2;a[m]=1;let b=[1];for(let j=0;j<n;j++)b=mul(b,[2,2],3);b=Array(s).fill(0).concat(b);b[0]=mod(b[0]-1,3);return 2*(gcd(a,trim(b)).length-1)-1;}
function lap(m,n,s){const f=m*n,L=Array.from({length:2*f},(_,i)=>Array.from({length:2*f},(_,j)=>3*Number(i===j)));
const idx=(x,y)=>mod(x-Math.floor(y/n)*s,m)+m*mod(y,n);
for(let i=0;i<f;i++) for(const [x,y] of [[0,0],[1,0],[0,1]]) {const j=f+idx(i%m+x,Math.floor(i/m)+y);L[i][j]--;L[j][i]--;}
return L;}
function rank(A,d,p){A=A.map(r=>r.map(x=>mod(x,d)));let k=0;
for(let j=0;j<A[0].length&&k<A.length;j++){let t=A.findIndex((r,i)=>i>=k&&r[j]%p!==0);if(t<0)continue;[A[k],A[t]]=[A[t],A[k]];let u=1;while(A[k][j]*u%d!==1)u++;for(let i=k+1;i<A.length;i++){let c=A[i][j]*u%d;for(let h=0;h<A[i].length;h++)A[i][h]=mod(A[i][h]-c*A[k][h],d);}k++;}
return [k,A.slice(k).map(row=>row.map(x=>x/p))];}
function check(m,n,s,p){const f=m*n,L=lap(m,n,s);const [r,B]=rank(L,p*p,p);const r2=rank(B,p,p)[0];
const predicted=p===3?formula3(m,n,s):[[1,0],[0,1],[1,-1]].reduce((sum,[x,y])=>{let q=1;while((q*y)%n||mod(q*x-(q*y/n)*s,m))q++;return sum+f/q;},-3);
if(2*f-r-1!==predicted|| (f%p!==0 && r2!==predicted))throw Error([m,n,s,p,r,r2,predicted]);return [predicted,r2];}
let count=0;
for(let m=1;m<=35;m++)for(let n=1;m*n<=35;n++)for(let s=0;s<m;s++){check(m,n,s,3);count++;if(m*n%2){check(m,n,s,2);count++;}}
for(const [m,n,s,p] of [[3,3,0,2],[9,1,7,2],[8,8,0,3],[64,1,62,3],[9,9,0,3]])console.log(m,n,s,p,check(m,n,s,p));
console.log(count,'small quotient/prime checks passed');
```
