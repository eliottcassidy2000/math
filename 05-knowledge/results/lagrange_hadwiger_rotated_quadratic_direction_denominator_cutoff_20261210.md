# A denominator cutoff for three-coloring rotated quadratic direction banks

With sixfold rotational closure of the allowed directions, a proper three-coloring of the generated unit-distance graph is automatically additive up to a constant. Applied to a unit direction \(\alpha\) with rational trace \(\alpha+\alpha^{-1}=m/n\), this gives an exact denominator cutoff: **three colors exist if and only if \(3\nmid n\)**. When \(n\) is odd and divisible by 3, exactly four colors are needed. Both claims continue to hold for the full induced unit-distance graph on the generated ring, not just for the specified directions.

This extends the [Eisenstein component rigidity](https://github.com/eliottcassidy2000/math/commit/0e3fc38092cea9af917797fd9712b5b3c91482cf). The rotation closure is essential to the argument; the construction is different from the [one-parameter monomial Cayley graph without adjoined \(60^\circ\) rotations](https://arxiv.org/html/2610.09474v1), and does not answer its open coloring questions.

## 1. Additivity from translated triangles

Let \(\omega=e^{i\pi/3}\), \(\mathcal O=\mathbb Z[\omega]\), and let a nonempty set \(S\) of unit vectors satisfy \(\omega S=S\). Let \(G=\langle S\rangle_{\mathbb Z}\subset\mathbb C\). With vertex set \(G\) and edges from steps in \(S\), every proper three-coloring has the form \(c(x)=c(0)+\lambda(x)\), where \(\lambda:G\to\mathbb F_3\) is additive, vanishes on \((1+\omega)G\), and is nonzero at every step in \(S\).

Indeed fix \(u\in S\). In each translate of the triangular lattice \(u\mathcal O\), the unique coloring up to permutation is \(c(x+u(a+b\omega))=c(x)+\sigma_x(a-b)\) modulo 3. For any other allowed step \(v\), the three parallel \(v\)-edges from the triangle with offsets \(0,u,\omega u\) to its translate by \(v\) force \(\sigma_x=\sigma_{x+v}\); opposite orientations would give one edge with zero color difference. Connectivity now makes the \(u\)-increment independent of \(x\). Apply this separately for every \(u\), and sum increments along paths: \(c(x)-c(0)\) is additive. Also the \(\omega u\)-increment is the negative of the \(u\)-increment. These relations give the specified quotient, an \(\mathbb F_3\)-vector space since \((1+\omega)(2-\omega)=3\). Conversely any linear functional on this quotient avoiding zero on the step images is a proper three-coloring. Thus the quotient is an exact test, not just a sufficient construction.

## 2. Rational trace: the number of three-colorings

Take coprime integers \(m,n\) with \(n>0,\ |m|<2n\), and \(\alpha\) on the unit circle satisfying \(\alpha^2-(m/n)\alpha+1=0\). Assume \(\alpha\notin\mathbb Q(\omega)\). Use \(S=\{\omega^i\alpha^j:i,j\in\mathbb Z\}\); its additive span is the ring
\[
 A=\mathcal O[\alpha,\alpha^{-1}]=\mathcal O[1/n]\oplus\mathcal O[1/n]\alpha .
\]
Bézout applied to \(m,n\) puts \(1/n\) in the ring because \(\alpha+\alpha^{-1}=m/n\). The quadratic relation and independence over \(\mathbb Q(\omega)\) give the stated free basis.

If \(3\mid n\), reduction modulo \(1+\omega\) is the zero ring, so a three-coloring is impossible. If \(3\nmid n\), put \(a=m/n\bmod3\); the quotient is \(\mathbb F_3[X]/(X^2-aX+1)\). The values \(c_j=\lambda(\alpha^j)\) satisfy \(c_{j+2}=a c_{j+1}-c_j\), and all must be nonzero.

* When \(a=0\), \(c_{j+2}=-c_j\), so each of the four nonzero starting pairs works. There are 12 labeled colorings when the additive constant is included.
* When \(a=\pm1\), the quadratic has a double root \(\epsilon=-a\). All solutions are \(c_j=\epsilon^j(B+Cj)\); a nonzero \(C\) cannot work since \(j\) runs through every residue modulo 3. There are two working linear forms and six labeled colorings.

These counts stay true when all actual unit distances in \(A\) are included. For \(a=\pm1\), the working forms are nonzero multiples of the ring projection \(X\mapsto\epsilon\), so all actual norm-one elements have nonzero output (they are units of \(A\), which is closed under complex conjugation). For \(a=0\) the residue ring is \(\mathbb F_9\) with \(X^2=-1\), and conjugation fixes \(\mathbb F_3\) and sends \(X\mapsto-X\). The mod-3 norm-one traces of a real pair of coefficients \((x,y)\) have \(x^2+y^2=1\), so they lie on the two axes: exactly one coefficient is nonzero. The four working linear forms avoid zero on both axes.

If \(3\mid n\) and \(n\) is odd, evaluate the ring instead in \(\mathbb F_4=\mathcal O/(2)\). The polynomial \(X^2-(m/n)X+1\) has a nonzero root there (1 when \(m\) is even; an order-three unit when \(m\) is odd). Evaluation at that root is a ring map. All norm-one elements of \(A\) are units, hence their residues are nonzero. This is a four-coloring of the full induced graph and of its orbit-restricted subgraph. When \(6\mid n\) the lower bound of four still applies, but this argument supplies no matching upper bound.

## 3. A finite obstruction from only three direction orbits

When \(3\mid n\), take a triangular strip along the \(n\) steps \(\alpha\) from 0 to \(n\alpha\), a second along the \(n\) steps \(\alpha^{-1}\) from there to \(m\), and a third of length \(|m|\) in direction \(\operatorname{sign}(m)\) from 0 to \(m\). A length-\(h\) strip in direction \(u\) has the vertices \(ju, ju+\omega u\) for \(0\le j\le h\) (and translate as needed); adjacent elementary triangular faces share edges. Thus its end colors agree exactly when \(3\mid h\). The first two strips force 0 and \(m\) equal, while the third forces them different since \(3\nmid m\). The strips cost at most \(4n+2|m|+4\) vertices after accounting for their shared endpoints.

For \(m/n=1/3\), this gives a **17-vertex induced four-chromatic unit-distance graph** (31 edges) in the ring generated by \(\omega\) and \((1+i\sqrt{35})/6\). A smaller witness may exist; minimality is not claimed. What matters is that a single denominator relation yields a bounded family of finite witnesses. The [marked-path conductor model](https://github.com/eliottcassidy2000/math/commit/a4bbe894dcdb1fa2c74c35d81769c4540f630ee5) provided the parallel cue to enforce an endpoint relation by one path rather than reconstructing a whole basis.

## Replay

In the strip computation a vertex is stored as \((A+B\alpha)/n\), with \(A=a+b\omega,\ B=c+d\omega\). A difference has unit length exactly when \(bc=ad\) and
\[
 n(a^2+ab+b^2+c^2+cd+d^2)+m\{a(c+d)+bd\}=n^3.
\]
This follows by expanding its conjugate norm and equating the \(\alpha\) coefficient to zero. The replay adds **all** such edges, checks three-color impossibility and the four-color map when \(n\) is odd, and checks the three possible mod-3 recurrence counts.

```js
const mod=(a,m)=>(a%m+m)%m;
function fixture(m,n){
 const add=(a,b)=>a.map((x,i)=>x+b[i]), scale=(a,k)=>a.map(x=>x*k);
 const Z=[0,0,0,0], U=[0,0,n,0], V=[m,0,-n,0], W=[Math.sign(m)*n,0,0,0];
 const rot=([a,b,c,d])=>[-b,a+b,-d,c+d];
 const seen=new Map();
 function strip(x,u,k){for(let j=0;j<=k;j++){
  const p=add(x,scale(u,j)),q=add(p,rot(u));
  for(const t of [p,q])seen.set(t.join(","),t);
 }}
 strip(Z,U,n);strip(scale(U,n),V,n);strip(Z,W,Math.abs(m));
 const points=[...seen.values()],idx=z=>points.findIndex(v=>v.every((x,i)=>x===z[i]));
 const edge=(x,y)=>{
  const [a,b,c,d]=x.map((t,i)=>t-y[i]);
  return b*c===a*d&&n*(a*a+a*b+b*b+c*c+c*d+d*d)+m*(a*(c+d)+b*d)===n*n*n;
 };
 const adj=points.map(x=>points.flatMap((y,j)=>edge(x,y)?[j]:[]));
 const C=Array(points.length).fill(-1);
 for(const [v,c] of [[Z,0],[U,1],[rot(U),2]])C[idx(v)]=c;
 let nodes=0;
 function search(c){
  if(++nodes>100000)throw ["cap",m,n];
  let i=-1,S=[];
  for(let j=0;j<c.length;j++)if(c[j]===-1){
   const L=[0,1,2].filter(z=>adj[j].every(h=>c[h]!==z));
   if(!L.length)return false;
   if(i===-1||L.length<S.length){i=j;S=L;}
  }
  if(i<0)return true;
  for(const z of S){c[i]=z;if(search(c))return true;c[i]=-1;}return false;
 }
 if(search(C))throw ["three colors",m,n];
 if(n%2){
  const color=([a,b,c,d])=>m%2?mod(a+d,2)+2*mod(b+c+d,2):mod(a+c,2)+2*mod(b+d,2);
  if(adj.some((L,i)=>L.some(j=>color(points[i])===color(points[j]))))throw ["four colors",m,n];
 }
 return [m,n,points.length,adj.reduce((s,L)=>s+L.length,0)/2];
}
const out=[[1,3],[1,6],[1,9],[2,9],[5,9],[5,12],[1,15]].map(([m,n])=>fixture(m,n));
for(let a=0;a<3;a++){
 let count=0;
 for(let x=1;x<3;x++)for(let y=1;y<3;y++){
  let u=x,v=y,ok=true;
  for(let j=0;j<24;j++){if(!u)ok=false;[u,v]=[v,mod(a*v-u,3)];}
  if(ok)count++;
 }
 if(count!==(a===0?4:2))throw [a,count];
}
console.table(out);
```
