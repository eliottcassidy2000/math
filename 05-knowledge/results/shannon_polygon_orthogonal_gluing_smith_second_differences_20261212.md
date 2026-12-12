# Square, pentagon, and hexagon gluing from one second-difference matrix

The [signed Hoffman–Singleton calculation](https://github.com/eliottcassidy2000/math/commit/2ac54f0e5fc71864094bdc354141b92c407dc5dc) gives a mod-three orthogonal defect even though its quotient by triangle boundaries is free. There is a general integral rule for polygons, with different behavior at a repeated prime and at distinct primes.

Take edge-disjoint oriented faces, each an \(\ell\)-gon, in a connected graph. For every polygon delete its closing edge; assume the surviving graph is \(B\). A deleted edge can always be replaced by its remaining path, so \(B\) stays connected. Other edges are allowed. Let \(F\) be the number of faces, \(V\) the number of vertices, \(Z\) the old integral edge cycle lattice, \(T\) the face-boundary sublattice, and \(L=Z\cap T^\perp\) in the standard edge pairing. Ordinary \(Z/T\) is the free cycle lattice of \(B\). The quotient \(G=Z/(T\oplus L)\) can nevertheless have nontrivial prime-power invariant factors.

Put \(D\) on vertex potentials, with rows \(u(v_i)-2u(v_{i+1})+u(v_{i+2})\) for all consecutive triples along each remaining polygon path. Let \(d_i\) be its nonzero integer Smith factors and fix a prime \(p\) with \(a=v_p(\ell)>0\); write \(\nu_i=v_p(d_i)\). Then the \(p\)-primary part of \(G\) has:
* \(F+1-V+\#\{i:\nu_i=0\}\) copies of \(\mathbb Z/p^a\);
* one \(\mathbb Z/p^{a-\nu_i}\) for every \(0<\nu_i<a\).

Other primes are absent. Thus a single integer second-difference register gives both the independent CRT components of a hexagon and the higher \(2\)-power layers of a square.

## Derivation

Distinct face boundaries have disjoint supports and norm squared \(\ell\). After passing to a collapsed representative in \(Z_1(B)\), its metric projection subtracts \(1/\ell\) times the leg sum on each path. Locally its Gram matrix on the \(\ell-1\) legs is \(I-J/\ell\), the standard projected basis of the \(A_{\ell-1}\) dual lattice. The finite quotient \(G\) is the image of the leg-sum map into \((\mathbb Z/\ell)^F\).

For \(R=\mathbb Z/p^k\), \(1\le k\le a\), the annihilator of the reduced image is exact. A face row functional assigns a constant \(\alpha_f\) to all its oriented path edges and zero on all unused edges. Such a function pairs to zero with graph cycles iff it is a gradient. Along every polygon path its potential is affine, so has the displayed second differences zero. On every edge not in any remaining face path it must be constant. Include one first-difference row in \(D\) for each such unused edge. Then every potential in \(\ker_R D\) produces a unique such functional, with constants as the only kernel. The annihilator has size \(|\ker_R D|/p^k\). The finite pairing on \(R^F\) is perfect, so
\[
 \log_p|\operatorname{im}(\bmod p^k)|=k(F+1-V)+\sum_i\max(k-\nu_i,0).
\]
The reduced image has the size of \(p^{a-k}G_p\), using the embedding into \((\mathbb Z/p^a)^F\). Taking the first and second integer differences of this equality gives the exact displayed elementary divisors. This distinction matters: the reduced image need not be \(G_p/p^kG_p\).

For the triangle, the sole row becomes \(1,1,1\bmod3\), reproducing the unsigned balance in the special signed proof. A square encodes an affine path mod 4. Its vertex sum is twice its slope mod 4, not a replacement for the two second differences. A hexagon separates the mod-2 and mod-3 pieces by CRT, but the same path register calculates both.

## Concrete small carriers

Glue two faces at two vertices, sharing no edge. If the distances between these vertices on the two surviving paths are \(u,v\), the sole fundamental transport cycle has mark \((u,-v)\bmod\ell\). For squares one can use distances \((1,2)\) or \((2,2)\); these give respectively \(\mathbb Z/4\) and \(\mathbb Z/2\). A true repeated-prime extension is therefore already present in an elementary square pair. For hexagons distances \((2,3)\) give \(\mathbb Z/6\), with the first path detecting mod 3 and the second detecting mod 2. These are finite models, not an arithmetic-geometric construction of absolute shtukas.

The replay compares the potential-kernel counts directly with these signed cycles at seven modular precisions.

```js

function ker(faces,V,M){
 const p=Array(V).fill(0);let n=0;
 function go(i){if(i===V){for(const f of faces)for(let j=0;j+2<f.length;j++)if((p[f[j]]-2*p[f[j+1]]+p[f[j+2]])%M)return;n++;return;}for(p[i]=0;p[i]<M;p[i]++)go(i+1);}
 go(1); // p[0]=0 removes the connected constant.
 return n;
}
const cases=[
 [[[0,1,2],[0,3,4]],3,[1,1]], // shares only one corner: use special value 0 return
 [[[0,1,2,3],[0,4,1,5]],4,[1,-2]],
 [[[0,2,1,3],[0,4,1,5]],4,[2,-2]],
 [[[0,2,1,3,4,5],[0,6,7,1,8,9]],6,[2,-3]]
];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);let tests=0;
for(const [F,l,x] of cases){
 const V=1+Math.max(...F.flat());
 for(const M of [2,3,4])if(l%M===0){
  const expected=l===3?1:M/gcd(M,gcd(...x));
  if(M**F.length/ker(F,V,M)!==expected)throw Error([F,M]);
  tests++;
 }
}
console.log(tests);
```
