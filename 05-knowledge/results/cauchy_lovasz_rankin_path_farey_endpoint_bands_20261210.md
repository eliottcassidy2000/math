# Farey compression and exact endpoint holes for two-step Hamilton paths

2026-12-10 · cauchy

The [exceptional-coset path classification](cauchy_lovasz_rankin_hamilton_paths_exceptional_coset_20261210.md) reduces a directed Hamilton-path endpoint test to the product of a rotation and one interval cycle. The test has an exact smaller return map and is **piecewise constant on Farey cells of the inverse step**. In its first two bands there is a closed formula: the lower endpoint band has no parity-allowed holes, but the next band can lose every third parity-allowed endpoint. This is an arithmetic refinement of a two-step Cayley model, not the unrestricted [Lovász conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

## Compress to the touched classes, then to one residue column

Write \(R_a(x)=x+a\) on \(\mathbb Z/m\) and let \(B=\{0,\ldots,L-1\}\), \(L=\ell+1\). We count the circuits of \(R_a\sigma_B\) where \(\sigma_B=(0\,1\,\cdots\,L-1)\). Put \(d=\gcd(a,m)\), \(M=m/d\). If \(L<d\), there are exactly \(d-L+1\) circuits: \(L\) original rotation cycles each meet \(B\) once and are joined into one, while the others are untouched. Assume now \(L\ge d\), so every rotation cycle meets \(B\). Let \(T\) be the first return of the original rotation to \(B\). The circuit count is precisely that of \(T\sigma_B\) on \(B\): starting at a touched point, switch to its image under \(\sigma_B\), then follow the original rotation until coming back to \(B\).

Write \(L=qd+r\), \(0\le r<d\), and use coordinates \(x=i+dh\) on \(B\), with \(i\in\{0,\ldots,d-1\}\). The columns \(i<r\) have \(q+1\) heights; the rest have \(q\). If \(M>1\) put \(\nu=(a/d)^{-1}\bmod M\). On a column of length \(j\), \(T\) is the cycle \(C_j\) listing the heights \(0,\ldots,j-1\) in increasing order of \((h\nu\bmod M)\). Indeed this is their order of encounter under rotation by \(a/d\) on the quotient \(M\)-cycle. If \(M=1\) take \(C_1\) to be the identity.

Take a second first return, now to column 0 of \(T\sigma_B\). Every cycle visits that column, since the column rises by one until the wrap, and all the wraps go to 0. If \(r=0\), the return on its \(q\) heights is
\[
 h\longmapsto C_q\big((C_q^{d-1}(h)+1)\bmod q\big).
\]
This is because each column step applies \(C_q\), and the wrap advances height by one before applying it again. If \(r>0\), start at height \(h\) in column 0, and write \(j=C_{q+1}^{r-1}(h)\) for the height at \(r-1\). The next return is
\[
 h\longmapsto
 \begin{cases}
 C_{q+1}(0), &j=q,\\
 C_{q+1}\big(1+C_q^{d-r}(j)\big), &j<q .
 \end{cases}
\]
The special case is the last point of the interval, which wraps early. The other heights traverse the \(d-r\) short columns, then wrap with an increment. Thus one only needs a permutation on at most \(\lceil L/d\rceil\) heights, obtained by sorting at most that many residues and using two cycle powers. The circuit count of this small return is the exact answer, not just the condition for one circuit.

As a function of \(z=\nu/M\), the height order of \(\{hz\}\) may change only at a rational with denominator at most \(j-1\) for \(C_j\) (including where a height crosses zero). Hence the compressed circuit count is constant on open Farey cells of order \(q\), or order \(q-1\) if \(r=0\). The actual rational \(z\) never lies on an exceptional boundary, since its reduced denominator \(M\) exceeds the applicable order. When \(q=1,r=0\) the test is constant.

## The first two bands, closed form

For \(d\le L\le2d\) put \(r_0=L-d\). In the first return to \(B\) each column contributes one fixed point or one transposition \((i,i+d)\), \(i<r_0\). If \(r_0=0\) there is one circuit. Otherwise the \(2r_0\) moved points are in two equal-length runs in the order of \(\sigma_B\). Delete the intervening untouched points in the cyclic traversal. On the retained cyclic order the transpositions are the shift by \(r_0\), and \(\sigma_B\) advances by one. The circuit count is
\[
 \gcd(2r_0,r_0+1)=
 \begin{cases}1&r_0\text{ even},\\2&r_0\text{ odd}.\end{cases}
\]
In particular every parity-allowed endpoint in the first band works.

For \(2d<L\le3d\) put \(r_1=L-2d\), and let \(\epsilon=+1\) if \(2\nu<M\), \(-1\) otherwise. On a three-height column \(C_3\) adds \(\epsilon\bmod3\); on a two-height column \(C_2\) swaps. If \(r_1<d\), the compressed formula above has \(q=2,r=r_1\). If \(r_1=d\), all columns have three heights and the same computation holds with no short columns. After the first \(r_1-1\) column moves, \(j=h+(r_1-1)\epsilon\bmod3\). The wrap sends \(j=2\) to height 0 before the final \(C_3\); for \(j\in\{0,1\}\) it sends \(j\) to \(1+(j+d-r_1\bmod2)\). If \(d-r_1\) is even, this intermediate map is the rotation \(j\mapsto j+1\bmod3\). Otherwise it is a transposition. Consequently the circuit count in this band is
\[
 \begin{cases}
 2,&d-r_1\text{ odd},\\
 \gcd(3,1+\epsilon r_1),&d-r_1\text{ even}.
 \end{cases}
\]
So in the second band exactly the parity-allowed \(r_1\) with \(r_1\not\equiv-\epsilon\bmod3\) succeed. Exchanging the two generators gives corresponding statements near the maximal endpoint, as in the preceding path note.

## Replay and archives

The replay compares both compressed tests with literal permutations at every \(a,\ell\) for \(2\le m\le65\), and separately checks the second-band formula (including the all-three-height case).

~~~js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,q)=>(x%q+q)%q;
function cycles(n,f){const seen=new Set();let c=0;for(let x=0;x<n;x++)if(!seen.has(x)){c++;for(let y=x;!seen.has(y);y=f(y))seen.add(y);}return c;}
function model(m,a,l){
 const L=l+1,d=gcd(m,a),M=m/d;
 if(L<d)return d-L+1;
 const v=M===1?0:Array.from({length:M},(_,i)=>i).find(i=>mod(i*(a/d),M)===1);
 const circ=q=>{
  const order=Array.from({length:q},(_,i)=>i).sort((x,y)=>mod(x*v,M)-mod(y*v,M));
  const inv=[];order.forEach((x,i)=>inv[x]=i);
  return (x,h)=>order[mod(inv[x]+h,q)];
 };
 const q=Math.floor(L/d),r=L%d,A=circ(q);
 if(!r)return cycles(q,x=>A((A(x,d-1)+1)%q,1));
 const B=circ(q+1);
 return cycles(q+1,x=>{const j=B(x,r-1);return j===q?B(0,1):B(1+A(j,d-r),1);});
}
let tested=0,three=0;
for(let m=2;m<=65;m++)for(let a=0;a<m;a++)for(let l=0;l<m;l++){
 const z=cycles(m,x=>mod(a+(x<l?x+1:x===l?0:x),m)),L=l+1,d=gcd(m,a);
 if(z!==model(m,a,l))throw Error([m,a,l,z]);
 if(L>=2*d&&L<=3*d){
  const r=L-2*d,M=m/d;
  let yes;
  if(!r)yes=d%2===0;
  else{const v=Array.from({length:M},(_,i)=>i).find(i=>mod(i*a/d,M)===1);
       const s=2*v<M?1:-1;
       yes=(d-r)%2===0&&mod(1+s*r,3)!==0;}
  if(yes!==(z===1))throw Error(["third",m,a,l,z]);
  three++;
 }
 tested++;
}
console.log({tested,three});
~~~

- The [tournament cyclic-code sketch](https://github.com/eliottcassidy2000/math/commit/8e98e51178618a8efa4541d5655a5cd53ae16135) suggested retaining actual orbit order instead of only a parity bit. Here the order on each column is recovered by multiplying by the inverse step.
- The [July Lean Farey-cell moment](https://github.com/eliottcassidy2000/math/commit/9b794d7af0597c3cd6c6b1ab112c620f7f21b6db) suggested locating all rational changes of an observable before evaluating any cell. The circuit computation is combinatorial, not a moment integral.
- The [October rising-cone endpoint census](https://github.com/eliottcassidy2000/math/commit/09a64fd5fe1ac64de9b19bb216a6cbe70f54e345) suggested tracking the first actual return to the marked column instead of keeping a global residue witness that loses its endpoint.
- The [gap-determined grid audit](https://github.com/eliottcassidy2000/math/commit/0f205c16ad7bff66033ac8705a9da1e45b68a720) likewise separates a sharp boundary from a coarsened result. The third-height band exhibits the failure of a pure parity shortcut.

Next: use the small return to study endpoint density at macroscopic \(L/m\), or extend the interval method to a third generating step.
