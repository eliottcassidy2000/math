# Cyclic tensor seams realize arbitrary winding torsion

**Theorem.** Let \(d,m\ge2\) be coprime. There is a \(d\)-direction, \(m^{d-1}\)-port cyclic support with an order-\(d\) return seam. For \(k\ge d(m-1)+m+2\) factors, a nonempty bank \(S\subseteq\mathbb Z/d\) of marked displacement classes has
\[
H_1(X_S;\mathbb Z)\cong \mathbb Z/g\mathbb Z,\qquad
g=\gcd(d,\{s-s_0:s\in S\}),\quad s_0\in S.
\]
A single class leaves exactly order \(d\), and consecutive classes kill it. If \(k\) is divisible by \(d\), then over an odd or even finite field of size \(q\), every nontrivial \(g\)-torsion unit in \(\mathbb F_q^\times\) specifies a class with separate fixed frames for \(F\) and \(\rho F\) but no common one. Here \(F\) is coefficient Frobenius and \(\rho\) rotates the step directions. In particular \(d=3,m=2\) has **four ports and full off-diagonal support**; it produces a genuine order-three winding in characteristic two over \(\mathbb F_4\), unlike the reflected order-two mechanism.

This continues the [reflected parity bank](littlewood_loopless_tensor_reflected_seam_parity_torsion_20261212.md). It gives a different source of odd torsion than the [mixed parity registration defect](https://github.com/eliottcassidy2000/math/blob/20743ba2d24e4f2fb1e94b1adf860c4a5e00818a/research/frobenius_registered_seam_mixed_parity_smith_20261212.md): the construction below works with marked **closed tensor words**, not the span of open registration rows.

## Support and lattice

Put \(B=(\mathbb Z/m)^d/\langle\mathbf 1\rangle\). Write \(\rho e_i=e_{i+1}\) with indices modulo \(d\). A role has port \(p\in B\), and step \(i\) goes to \(p+\overline{e_i}\) at the next role. At the final step send the resulting port through \(\rho^{-1}\) before return. Read marked words, retaining every directed edge but imposing disk relations only on selected closed words. In the case \(d=3,m=2\), the three step vectors are the three nonzero elements of \(B\cong(\mathbb Z/2)^2\); all allowed edges are exactly the off-diagonal ones, with the closing permutation of the receiving ports.

The infinite cubic grid has vertex coordinates \(x\in\mathbb Z^d\). Put \(A=\{a\in\mathbb Z^d:\sum_i a_i=0\}\). The deck generators are translations \(h_a:x\mapsto x+ma\) and a glide \(G:x\mapsto\rho x+t\), where \(\sum_i t_i=k\) and \(t\) is constant modulo \(m\). Such \(t\) exists because \(d\) is invertible modulo \(m\). Indeed \(mA\) is the full kernel of the port map on each role slice: a sum-zero vector which is constant \(c\) modulo \(m\) has \(dc=0\), so \(c=0\). The same calculation gives every port on each slice. The action of \(G\) moves the slice by \(k\) and acts by \(\rho\) on its ports, so the wrap in the quotient is \(\rho^{-1}\).

The square-filled grid is simply connected: adjacent signed coordinate steps in distinct directions can be interchanged by square moves, then inverse pairs canceled. The deck group therefore gives the fundamental group after filling squares. The action is free on the grid (a nonzero power of \(G\) shifts the coordinate sum, while a nonzero translation has no fixed points). Its presentation is the semidirect product \(mA\rtimes\langle G\rangle\), with \(G h_a G^{-1}=h_{\rho a}\); normal forms are unique from their shifts of the sum and then their translations. The abelianization is
\[
\mathbb Z[G]\oplus A/(\rho-1)A
\cong\mathbb Z[G]\oplus\mathbb Z/d.
\]
The differences \(e_i-e_{i+1}\) generate \(A\), their sum is zero, and they all become equal in coinvariants. The map \(\lambda(a)=\sum_i i\,a_i\bmod d\) is well-defined there and maps each difference to \(-1\), proving exact order \(d\).

## Recovering every square from the restricted bank

A positive word with count vector \(v\) at a starting lift \(x\) closes precisely when
\[
x+v=Gx+ma,\qquad a\in A.
\]
Since the sum of \(v\) is \(k\), closure is exactly the componentwise congruence \(v_i\equiv (Gx-x)_i\bmod m\). Its class after squares is \([G]+\lambda(a)\). Conjugation leaves this abelian class unchanged, so cyclically moving the starting role back to the designated role zero is legitimate. Define the bank \(S\) to retain the closed words with \(\lambda(a)\in S\).

For an elementary square its two positive routes prescribe one step in each of two distinct directions. Take the least nonnegative coordinate counts in the required congruence classes subject to those two lower bounds. Their sum is at most \(d(m-1)+2\). The difference from \(k\) is a multiple of \(m\) and is at least \(m\). Assign one packet of \(m\) extra steps to any chosen direction; assign all other extras to direction zero. The one packet varies \(\lambda(a)\) over all \(d\) residues. Choose one in \(S\), and complete both routes by the same remaining ordered word. Their face boundaries differ by the square. The same count with no prescribed steps produces each of the selected boundary classes even at role zero. Adding the squares thus does not change \(H_1\), and after adding them the only additional relations are \([G]+s\) for \(s\in S\). Killing one and subtracting it from the others proves the formula.

## No common frame and the characteristic-two example

If \(d\mid k\), choose \(t=(k/d)\mathbf1\) so that the coordinate rotation commutes with \(G\) and acts trivially on \(H_1(X_S)\). For a coefficient field \(\overline{\mathbb F}_q\), flat gauges modulo vertex gauges are characters on \(H_1\), by trivializing a spanning tree. Characters valued in \(\mathbb F_q^\times\) are fixed by both coefficient Frobenius and rotated Frobenius. Each lifts separately to fixed edge weights: the first by the tree construction over \(\mathbb F_q\); the second by absorbing the gauge discrepancy on each orbit of vertices, solving a nonzero scalar equation \(z^{q^e-1}=c\) on an orbit of size \(e\).

A representative fixed by both would be invariant under coordinate rotation. For any index \(i\), the two paths of \(m\) identical steps in directions \(i\) and \(i+1\) from port zero at role zero have identical endpoints and are exchanged consecutively by rotation. Their difference is the deck translation \(m(e_i-e_{i+1})\), a generator of residual torsion. Equal path products therefore force the character to be trivial. For \(d=3,m=2,k=9\), one selected class gives two nontrivial fixed classes over \(\mathbb F_4\) with no joint lift. Over \(\mathbb F_2\) itself only the trivial class is fixed. This is a statement about one shared frame, not a prohibition on gluing with transition gauges.

## Exact four-port check

Rows are the boundaries projected to non-tree edges. Integral unit pivots leave one column with entries of gcd 3 for any single class, and zero columns for two classes, for each \(k=6,7,8,9\). The case \(k=6\) is an exact computation below the sufficient general bound, not a general cutoff claim.

```js
function test(k,R){
const N=4*k, id=(r,p,s)=>12*r+3*p+s, rot=p=>((p>>1)&1)|(((p^(p>>1))&1)<<1), pre=[[1,0,0],[0,1,0],[0,0,1]], del=[1,2,3], P=Array.from({length:N},(_,j)=>j);
const f=a=>P[a]===a?a:(P[a]=f(P[a])); const C=[];
for(let r=0;r<k;r++)for(let p=0;p<4;p++)for(let s=0;s<3;s++){let z=p^del[s];if(r===k-1)z=rot(rot(z));let a=f(4*r+p),b=f(4*((r+1)%k)+z);if(a===b)C.push(id(r,p,s));else P[a]=b;}
const ci=new Map(C.map((e,i)=>[e,i])), M=[], t=[k-2*(k%2),k%2,k%2];const lift=[];
for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++){let z=-x-y;lift[((x-z)&1)|(((y-z)&1)<<1)]=[x,y,z];}
for(let n=0;n<3**k;n++){let seq=[],v=[0,0,0],b=n,u=0;for(let r=0;r<k;r++){const s=b%3;b=Math.floor(b/3);seq.push(s);v[s]++;u^=del[s];}let p=[0,1,2,3].find(p=>(p^u)===rot(p)),x=lift[p],gx=[x[2],x[0],x[1]].map((z,i)=>z+t[i]),a=x.map((z,i)=>(z+v[i]-gx[i])/2);if(a.some(z=>!Number.isInteger(z)))throw Error("lift");let c=((a[1]+2*a[2])%3+3)%3;if(!R.includes(c))continue;let row=new Int32Array(C.length);for(let r=0;r<k;r++){let j=ci.get(id(r,p,seq[r]));if(j!==undefined)row[j]++;p^=del[seq[r]];}M.push(row);}
let j=0;
for(;j<C.length;j++){let a=-1,b=-1;for(let r=j;r<M.length&&a<0;r++)for(let l=j;l<C.length;l++)if(Math.abs(M[r][l])===1){a=r;b=l;break;}if(a<0)break;[M[j],M[a]]=[M[a],M[j]];for(const row of M)[row[j],row[b]]=[row[b],row[j]];for(let r=j+1;r<M.length;r++){let z=M[r][j]*M[j][j];if(z)for(let l=j;l<C.length;l++)M[r][l]-=z*M[j][l];}}
return {k,R,remaining:C.length-j,rows:[...new Set(M.slice(j).map(row=>[...row.slice(j)].join(",")).filter(s=>/[1-9]/.test(s)))]};
}
for(let k of [6,7,8,9])for(let R of [[0],[1],[2],[0,1]])console.log(test(k,R));
```
