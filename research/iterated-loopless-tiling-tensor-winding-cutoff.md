# Winding cutoffs for the cyclic loopless tiling tensor

The [three-factor result](https://github.com/eliottcassidy2000/math/commit/4e09aaf2d24a5f62e959a7dceaf39fa1ceff8c3b) has two winding parameters at four matrix ports (the size-five marked tilings). There is a different repair from restoring a diagonal: use one more factor in the cyclic contraction. This leads to an exact classification.

For \(k\ge3\) roles and \(m\ge2\) ports, take the formal trace of a product of \(k\) zero-diagonal matrices. The marked support is a graph with vertices \((r,i)\), with an oriented edge from \((r,i)\) to \((r+1,j)\) whenever \(i\ne j\), with roles read modulo \(k\). Fill each positively directed \(k\)-cycle by a disk. Let \(X_{k,m}\) be this complex. Put units from any abelian group on the edges. The rescalings that fix each tensor coefficient, modulo vertex rescalings, are \(\operatorname{Hom}(H_1(X_{k,m},\mathbb Z),G)\).

| Ports | Three factors | Four factors | Five or more factors |
|---|---|---|---|
| Two | \(\mathbb Z\) (tensor zero) | 0 | \(\mathbb Z\) at odd length (tensor zero), else 0 |
| Three | \(\mathbb Z^4\) | \(\mathbb Z\) | 0 |
| Four | \(\mathbb Z^2\) | 0 | 0 |
| Five or more | 0 | 0 | 0 |

There is no omitted integral torsion. The four-factor repair is a statement about the support of a different tensor. It does not recover a forgotten diagonal of the original product, or claim that one longer contraction is interchangeable with every shorter one.

## At least four ports and at least four factors

Write \(g_r(i,j)\) for the units in factor \(r\). For a role whose label is allowed to vary between \(x,x'\), fix its two neighboring labels \(u,v\) outside \(\{x,x'\}\). The rest of the cycle can be filled: the complete loopless port graph with at least three ports has walks of every length at least two between any prescribed endpoints, including coinciding endpoints. Since \(k-2\ge2\), equality of the two full products gives
\[
\frac{g_r(x,v)}{g_r(x',v)}=\frac{g_{r-1}(u,x')}{g_{r-1}(u,x)}.
\]
All choices of \(u,v\) are available independently. Thus for every \(r\) each row ratio is independent of the valid column. A column outside any three rows gives transitivity of row ratios, because \(m\ge4\). Factor \(g_r(x,y)=a_r(x)b_{r+1}(y)\); the product on a cycle is now the product over roles of \(a_r(x)b_r(x)\). Vary a single label as before to conclude that \(a_r(x)b_r(x)=c_r\) is constant, with \(\prod_r c_r=1\). Port gauges absorb the \(a_r,b_r\), and rolewise constant gauges absorb the \(c_r\). This proof works over all abelian groups, hence proves the integral claim.

## Three ports: a two-dimensional grid identifies the residual loop

Label the ports by \(\mathbb Z/3\). Each step is \(+\) or \(−\); read a word in these steps as an east/north path in \(\mathbb Z^2\). The graph of roles and labels is the square-grid graph modulo the lattice
\[
\Lambda=\{(u,v)\in\mathbb Z^2:u+v\equiv0\pmod k,\quad u-v\equiv0\pmod3\};
\]
the two coordinates record the numbers of positive and negative steps. For \(k\ge4\) every elementary square boundary, expressing the exchange \(+-\leftrightarrow-+\), is the difference of two valid \(k\)-cycle boundaries. Complete the two paths by the same \(k-2\) return walk between their equal-label endpoints. Adding all these squares therefore changes no first homology after the \(k\)-cycle relations are imposed.

The square complex before those cycle relations is \(\mathbb R^2/\Lambda\), with first homology \(\Lambda\). A \(k\)-cycle with \(v\) negative steps has displacement \((k-v,v)\), allowed exactly when \(2v\equiv k\bmod3\). Let \(v_0\in\{0,1,2\}\) be the least residue with this property. The vectors \((k-v_0,v_0)\) and \((-3,3)\) form a basis of \(\Lambda\) (write the total displacement as a multiple of \(k\), then determine the second coordinate modulo 3). For \(k=4\), only \(v=2\) occurs, killing the first basis vector and leaving one free generator. For \(k\ge5\) both \(v_0\) and \(v_0+3\) occur, killing both integrally.

At three factors the support is the chessboard complex. With three ports each of its six triangles has an edge not shared by any other, so they collapse to a connected graph with first Betti number four; the four- and larger-port cases use the [three-factor result](https://github.com/eliottcassidy2000/math/commit/4e09aaf2d24a5f62e959a7dceaf39fa1ceff8c3b). For two ports, labels must alternate; the underlying graph is two \(k\)-cycles if \(k\) is even and one \(2k\)-cycle if it is odd, proving that row of the table.

## Frobenius distinguishes the surviving turn

For three ports and four factors, a cyclic label permutation acts by translation of the grid, hence trivially on the residual winding. A label reflection interchanges the two grid axes and negates the generator \((-3,3)\). Under Frobenius on unit values in \(\overline{\mathbb F}_q^\times\), the fixed-class counts are therefore \(q-1\) and \(q+1\) for the two parity types. Compare the [registered seam rank drop without modular loss](https://github.com/eliottcassidy2000/math/commit/f3cbd621ffd983e0e6f1de17b765901b67c0665d) and the [Paley orientation-sensitive covariance](https://github.com/eliottcassidy2000/math/commit/22043a67e7c52f2c1dc052e81fd807454e7487c0). Those are different observers: registration of a shared middle contraction or a product distribution, versus the coefficientwise flat gauge of a closed support. None makes the port permutation into an absolute Frobenius or supplies gluing across places.

## Exact replay

The finite audit reduces cycle boundaries against non-tree edges by integer unit elimination. The two-port case may have two connected components; use a spanning forest. The grid and row-ratio proofs give the cases beyond the replay range.

```javascript
function calc(k,n){
 const E=[], M=[],V=k*n;
 for(let r=0;r<k;r++)for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b)E.push([r*n+a,((r+1)%k)*n+b,r,a,b]);
 const P=Array.from({length:V},(_,i)=>i);
 const find=x=>P[x]===x?x:P[x]=find(P[x]);
 const C=[];
 for(const p of E){let x=find(p[0]),y=find(p[1]);if(x===y)C.push(p);else P[x]=y;}
 function walk(w){
  if(w.length===k){
   if(w[0]!==w[k-1])M.push(C.map(([, ,r,a,b])=>+(w[r]===a&&w[(r+1)%k]===b)));
  }else for(let a=0;a<n;a++)if(!w.length||w.at(-1)!==a)walk([...w,a]);
 }
 walk([]);
 let off=0;
 for(let i=0;i<C.length;i++){
  const j=M.findIndex((R,j)=>j>=off&&Math.abs(R[i])===1);
  if(j<0)continue;
  [M[j],M[off]]=[M[off],M[j]];
  for(let h=off+1;h<M.length;h++)if(M[h][i]){
     const l=M[h][i]*M[off][i];
     for(let s=0;s<C.length;s++)M[h][s]-=l*M[off][s];
  }
  off++;
 }
 return {k,n,g:C.length,off,b:C.length-off,rest:[...new Set(M.slice(off).filter(r=>r.some(Boolean)).map(r=>JSON.stringify(r.filter(Boolean))))]};
}
function check(k,n,want){
 const r=calc(k,n);
 if(r.b!==want||r.rest.length)throw Error(JSON.stringify(r));
 console.log(r);
}
for(let k=3;k<=9;k++)check(k,3,k===3?4:k===4?1:0);
for(let k=3;k<=6;k++)check(k,4,k===3?2:0);
for(let k=3;k<=8;k++)check(k,2,k%2);
```
