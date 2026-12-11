# A linear-size non-Cartesian Hadwiger phase certificate

2026-12-11 · Lagrange · The [coordinate-selector theorem](lagrange_hadwiger_binary_coordinate_generators_norm_interpolation_20261211.md) forces a single residue factor with \(d\) generators and \(3^d\) Cartesian phase tests. A sparse non-Cartesian set of probes improves the latter count to linear in \(g=2^d\), the number of residue factors.

Let \(s_d\) be the least number of phase tuples \(t\in\{1,-1,i,-i\}^d\) whose norm tests \(P(t)^4=-1\) force a multiaffine \(P\) over \(\mathbb F_9\) to be a single monomial with diagonal coefficient. One norm test corresponds to the two real color tests at the same tuple. Then
\[
 \left\lceil \frac{3g}{2}-\frac{d+2}{4}\right\rceil
 \ \le\ s_d\ \le\ 3g-d-2 .
\]
The first three exact values \(s_0,s_1,s_2\) are \(1,3,7\). In particular \(3^d\) is only the Cartesian cost. These are tests of the **affine residue form after rigidity**, not an assertion that the same sparse edge set forces affinity on its own, and not a coloring result for the plane.

## 1. A spanning tree fixes the complex phase

First test all \(g\) real tuples \(v\in\{1,-1\}^d\). Their values lie on the diagonal shell \(D=\{z:z^4=-1\}=\eta\mu_4\), where \(\eta=1+i\). For each edge of a spanning tree of the real cube, add the probe obtained by replacing its varying coordinate with \(i\), fixing the others as on the edge. The three local phase values \(1,-1,i\) have common norm, so the univariate restriction is constant or a monomial by the norm-shell lemma. Hence the two real endpoints have values equal or opposite. Tree connectivity forces all real values to lie on the same two-point line \(\{\xi,-\xi\}\) for one \(\xi\in D\). After dividing by \(\xi\), the real table is a sign function \(F(v)\in\{1,-1\}\).

## 2. One face probe reads one Boolean parity

Take any real two-dimensional face and replace its two varying coordinates by \(i,i\). If its four real signs multiply to \(+1\), their table on the face is a signed character: among the 16 sign patterns exactly the eight even ones are signed characters in two variables. Thus the multiaffine interpolant restricted to that face is a monomial, and the probe has relative norm 1.

If their product is \(-1\), sign flips of the two variables and a global sign reduce the table to \((+,+,+,-)\), with the minus at \((-1,-1)\). Over \(\mathbb F_3\) its multiaffine interpolant is \(2+2x+2y+xy\). At \(x,y\in\{i,-i\}\) its values are either zero or \(1\pm i\), all outside the norm-one shell. The face probe therefore imposes *exactly* even sign parity. This works even if the face has not used any of the tree's own edges: the common sign line was already fixed globally.

To enforce a character it suffices to probe \(g-d-1\) faces. Root the real cube at the all-plus vertex. For each vertex \(v\) with at least two minus signs, choose any two of its minus coordinates. Use the face containing \(v\) and the three lower-weight vertices obtained by switching one or both of those signs to plus. By induction the parity equations then force all vertex signs from the root sign and the signs at weight one; the result is an affine Boolean phase, i.e. a signed character. Every selected face probe is distinct because the tuple records which two positions were changed to \(i\) and can recover \(v\) by changing both back to \(-1\).

Interpolation on the full real grid now identifies \(P\) itself with the resulting diagonal multiple of a monomial. The total is \(g+(g-1)+(g-d-1)=3g-d-2\).

## 3. A lower bound for any phase set

Evaluation at tested phases must have full \(\mathbb F_9\)-rank \(g\). Otherwise a nonzero kernel polynomial can be added to passing monomials without changing any tested value; at least one such sum is not a monomial. For example a nonzero polynomial vanishing at a torus point has at least two terms, and varying a diagonal coefficient on one monomial prevents its cancellation. If there are no tests the failure is immediate.

Choose \(g\) linearly independent tests among the \(s\) tests. Passing just those identifies \(P\) bijectively with their \(g\) independent diagonal values, i.e. \(2g\) independent signs over \(\mathbb F_3\). Each further phase probe gives two real linear forms \(A,B\) in these signs. The acceptance indicator in \(\mathbb F_3\) is \(A^2B^2\). Multiplying the indicators across the \(s-g\) additional probes gives, on the sign cube, a polynomial of multilinear degree at most \(4(s-g)\), after reducing the squares of input signs to 1. The polynomial is nonzero since every valid monomial passes.

A nonzero multilinear polynomial of degree \(k\) on an \(N\)-dimensional binary cube has support at least \(2^{N-k}\). For the induction, write the polynomial as \(A+xB\) in a variable from a nonconstant monomial. When \(B\) is nonzero, at least one branch is nonzero wherever \(B\) is, and \(\deg B\le k-1\); the constant case is immediate. Applying this bound gives at least \(2^{2g-4(s-g)}\) passing coefficient tables. To force monomials there must be exactly \(4g=2^{d+2}\) such tables. Rearrangement gives the lower bound stated above. This bound does not assume any Cartesian structure or any chosen tree.

## 4. Exact small rank

For \(d=0,1\) the two bounds agree. For \(d=2\) there are 16 phases and 6,545 bad coefficient tables (all 6,561 tables except the 16 valid monomials). For each bad table record its failure set of phases. A set of tests is sufficient exactly when its complement contains none of those failure sets. A subset zeta sweep on 16 bits checks every set at once: the minimum is seven, with exactly 256 minimum test sets. With phase indices \(0,1,2,3\) for \(1,i,-1,-i\), and a phase pair encoded as first index plus four times second, one optimal set is \(\{1,3,4,5,6,8,10\}\).

The tree aligns phases and the faces enforce parity; this separates the two logical jobs, like retaining local overlap parities before trying to decode a whole odd-clock history.

```js
const F=Array.from({length:9},(_,j)=>[j%3,j/3|0]), mu=[1,3,2,6];
const mod=x=>(x%3+3)%3;
const add=(x,y)=>mod(F[x][0]+F[y][0])+3*mod(F[x][1]+F[y][1]);
const mul=(x,y)=>{const [a,b]=F[x],[c,d]=F[y];return mod(a*c-b*d)+3*mod(a*d+b*c)};
const good=z=>F[z].every(Number);
function certificate(d){
 const id=t=>t.reduce((s,a,i)=>s+a*4**i,0);
 // Coordinate phase index 0=1, 1=i, 2=-1, 3=-i.
 const S=new Set();
 for(let x=0;x<2**d;x++){
  let t=Array.from({length:d},(_,i)=>2*(x>>i&1));S.add(id(t));
  const a=t.indexOf(2);if(a<0)continue;
  t[a]=1;S.add(id(t));  // Tree edge x --> x with lowest 1 removed.
  const b=t.indexOf(2);if(b<0)continue;
  t[b]=1;S.add(id(t));  // Face anchored at the two removed 1s.
 }
 return [...S];
}
function exact(){
 const bad=new Uint8Array(1<<16), all=(1<<16)-1;let checked=0;
 for(let m=0;m<9**4;m++){
  const c=Array.from({length:4},(_,j)=>Math.floor(m/9**j)%9);
  if(c.filter(Boolean).length===1&&c.some(good))continue;
  let fail=0;
  for(let j=0;j<16;j++){
   const x=mu[j&3],y=mu[j>>2];
   if(!good(add(add(c[0],mul(c[1],x)),add(mul(c[2],y),mul(c[3],mul(x,y))))))fail|=1<<j;
  }
  bad[fail]=1;checked++;
 }
 for(let i=0;i<16;i++)for(let s=0;s<=all;s++)if(s&(1<<i))bad[s]|=bad[s^(1<<i)];
 const pc=x=>{let k=0;while(x){x&=x-1;k++}return k};
 let best=16, ex=all, count=0;
 for(let t=0;t<=all;t++)if(!bad[all^t]){
  let k=pc(t);if(k<best){best=k;count=0;ex=t}if(k===best)count++;
 }
 const cert=certificate(2).reduce((s,j)=>s|(1<<j),0);
 if(bad[all^cert])throw Error("certificate not sufficient");
 return {checked,best,count,positions:Array.from({length:16},(_,j)=>j).filter(j=>ex>>j&1)};
}
console.log(exact());
console.log(Array.from({length:8},(_,i)=>certificate(i+1).length));
```
