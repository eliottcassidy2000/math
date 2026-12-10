# Frobenius can preserve a Petersen center orbit without preserving any labeled center

December 10, 2026. The [Klein and Lagrangian censuses](harmonic_dyadic_petersen_all_rank_six_charts_klein_count_20261210.md) count actual centers over \(\mathbb F_q\). There is another natural count: geometric centers over \(\overline{\mathbb F}_2\), up to the five-label action, whose **orbit** is fixed by \(q\)-Frobenius. The relabeling can compensate Frobenius even when no member of that orbit is rational individually.

For \(q=2^f\), the exact number of Frobenius-stable geometric projection orbits is
\[
 \boxed{\text{Lagrangian: }(q-1)(q^2+2)}
\]
and
\[
 \boxed{\text{full Klein: }q^4-q^3+2q^2-5q+
       \begin{cases}8&f\ \text{even},\\6&f\ \text{odd}.\end{cases}}
\]
For example, over \(\mathbb F_2\) there are six Frobenius-stable Lagrangian orbits and twelve full Klein orbits, although neither set has an individually rational admissible center. This is an exact distinction between an unlabeled class and an available chart; it does not create ten distinct affine labels over \(\mathbb F_2\).

## Twisted fixed points and the same secant arrangement

Let \(\Phi\) be \(q\)-Frobenius and write \(G=S_5\). The required count is
\[
 |G|^{-1}\sum_{g\in G} \#\operatorname{Fix}(g\Phi).
\]
In fact in each \(\Phi\)-stable geometric orbit, every \(x\) has \(|\operatorname{Stab}(x)|\) choices of \(g\) with \(g\Phi x=x\); summing over the orbit gives \(|G|\). An orbit not preserved by \(\Phi\) contributes zero.

Use the binary Plücker hyperplanes from the [full center count](harmonic_dyadic_petersen_all_rank_six_charts_klein_count_20261210.md). If a twisted fixed point lies on any forbidden hyperplane, it lies on its full \(g\)-orbit. Thus do inclusion–exclusion over the *intersections of hyperplane orbits*, producing \(g\)-stable binary flats. Each flat \(U\) descends under the semilinear operator \(g\Phi\) to a dimension-\(\dim U\) vector space over \(\mathbb F_q\) with its quadratic form. This is ordinary finite-field linear descent (one can first use the finite extension of degree \(\operatorname{ord}(g)\)); it also counts all fixed projective rays via scalar Hilbert 90.

If the form is nonzero on the polar radical, the descended quadratic zero count is \(q^{d-1}\), as in the untwisted case. If it vanishes on the radical, use the descended nondegenerate quotient of rank \(2r\). Its split sign is the untwisted sign multiplied by \((-1)^{\mathrm{rank}(1-g)}\), with the rank on that quotient. Indeed split type records whether Frobenius fixes the two families of maximal isotropic subspaces or swaps them. The isometry \(g\) swaps them exactly when its Dickson character is odd, given by \(\operatorname{rank}(1-g)\bmod2\) in characteristic two. See [Nebe, equivariant quadratic forms, Lemma 3.1](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.12748) and the [orthogonal-space rank convention](https://magma.maths.usyd.edu.au/magma/handbook/text/319). Thus a nonsplit binary restriction contributes its sign raised to \(f\), times this twist sign. The zero-vector formula is \(q^{d-1}+\sigma(q-1)q^{d-r-1}\); for a zero restriction use \(q^d\). Subtract one and divide by \(q-1\).

## Exact class sums

The seven class sizes in the order \(1,2,2^2,3,3\cdot2,4,5\) are \(1,10,15,20,20,30,24\). The polynomials for \(\#\operatorname{Fix}(g\Phi)\) are below, with \(\tau=(-1)^f\).

| Cycle type of \(g\) | Lagrangian | Full Klein |
|---|---|---|
| \(1\) | \(q^3-24q^2+156q-264-40\tau\) | \(q^4-24q^3+207q^2-734q+860+44\tau\) |
| \(2\) | \(q^3-6q^2+8q\) | \(q^4-6q^3+11q^2-6q\) |
| \(2^2\) | \(q^3-4q^2+4q\) | \(q^4-4q^3-q^2+14q-4+4\tau\) |
| \(3\) | \(q^3-3q+2\tau\) | \(q^4-3q^2-2q+2+2\tau\) |
| \(3\cdot2\) | \(q^3-q\) | \(q^4-q^2\) |
| \(4\) | \(q^3\) | \(q^4-q^2\) |
| \(5\) | \(q^3+q^2+q+1\) | \(q^4+q^3+2q^2+q-\tau\) |

Weighted averaging cancels every parity term on the Lagrangian side. On the full Klein side only the constant retains parity. The constant-chart symmetry census and this Frobenius-descent census answer different questions, so the numerical discrepancy is expected.

## Binary-flat replay

The program returns coefficients in ascending degree, with the even-\(f\) row first. It computes each quotient Dickson rank as the dimension of the span of the polar radical together with all \(v+gv\), minus the radical dimension. All combinatorics runs over the at most 64 binary vectors.


```js
const verify=(lag)=>{
const d0=lag?5:6, N=1<<d0, par=n=>{let z=0;while(n){n&=n-1;z^=1;}return z;},bit=(n,i)=>(n>>i)&1;
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], points=[1,2,4,8,3,5,9,6,10,12],wedge=(a,b)=>pairs.reduce((p,[i,j],k)=>p+((bit(a,i)*bit(b,j)^bit(b,i)*bit(a,j))<<k),0);
const forms=new Set();for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){const l=wedge(points[i],points[j]);
const a=Array.from({length:6},(_,k)=>bit(l,k)<<(5-k)).reduce((a,b)=>a+b,0);
forms.add(lag?(a&31)^(bit(a,5)?31:0):a);}
const qs=v=>bit(v,0)*(lag?par(v):bit(v,5))^bit(v,1)*bit(v,4)^bit(v,2)*bit(v,3);
const members=M=>Array.from({length:N},(_,i)=>i).filter(i=>(M>>BigInt(i))&1n);
const dim=a=>{const P=new Map();for(let x of a){while(x){const d=31-Math.clz32(x);if(P.has(d))x^=P.get(d);else {P.set(d,x);break;}}}return P.size;};
const cls=[
["1",[0,1,2,3,4],1],["2",[1,0,2,3,4],10],["22",[1,0,3,2,4],15],["3",[1,2,0,3,4],20],["32",[1,2,0,4,3],20],["4",[1,2,3,0,4],30],["5",[1,2,3,4,0],24]];
const ans=[];
for(const [name,g,size] of cls){
  const gv=[1,2,4,8,0],b=Array.from({length:4},(_,i)=>gv[g[i]]^gv[g[4]]);
  const e=pairs.map(([i,j])=>wedge(b[i],b[j]));
  const G=Array.from({length:N},(_,i)=>{let v=lag?(i|(par(i)<<5)):i;const c=e.reduce((s,q,j)=>s^(bit(v,j)?q:0),0);return c&(N-1);});
  const action=h=>Array.from({length:d0},(_,i)=>par(h&G[1<<i])<<i).reduce((a,b)=>a+b,0);
  const full=(1n<<BigInt(N))-1n;let D=new Map([[full,1]]);const visit=new Set();
  for(const h of forms){if(visit.has(h))continue;const orb=[];let l=h;while(!visit.has(l)){visit.add(l);orb.push(l);l=action(l);}
   let H=0n;for(let i=0;i<N;i++)if(orb.every(l=>!par(l&i)))H|=1n<<BigInt(i);
   const C=new Map(D);for(const [U,n] of D){const V=U&H;C.set(V,(C.get(V)??0)-n);}
   D=new Map([...C].filter(([,n])=>n!==0));}
  const P=Array.from({length:2},()=>Array(d0).fill(0));
  for(const [U,n] of D){const S=members(U), R=S.filter(v=>S.every(w=>(qs(v^w)^qs(v)^qs(w))===0));
    const d=Math.log2(S.length),rd=Math.log2(R.length),r=(d-rd)/2,rad=R.some(qs);
    if(!d)continue;const zero=!r&&!rad;
    const sg=S.filter(x=>!qs(x)).length>S.length/2?1:-1;
    const dick=(dim([...R,...S.map(v=>v^G[v])])-rd)%2;
    for(let f=0;f<2;f++){for(let i=0;i<d-(zero?0:1);i++)P[f][i]+=n;
      if(r&&!rad)P[f][d-r-1]+=n*(dick?-1:1)*(f?sg:1);}
  }ans.push([name,size,...P]);
}return ans;
};
console.log(verify(true));
console.log(verify(false));
```
