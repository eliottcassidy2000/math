# Direction gluing from two small Frobenius-tensor tables, without enumerating the board

2026-12-12. Combine the [overlapping-circuit Smith calculation](lagrange_direction_gluing_relation_pairing_boundary_f9_quartet_20261212.md), the [prime-field isolating differences](https://github.com/eliottcassidy2000/math/commit/4f8b347ee52c274f29f752c543c6c8e98fabbdff), and the [twisted quadratic test](fermat_direction_gluing_frobenius_twisted_quadratic_gate_20261212.md). One can calculate both relation dimension and pairing rank by small homogeneous coefficient matrices, including nonlinear and overlapping relations, with no point-board enumeration.

## Separation range, including larger arcs

Let q=p^f, in either characteristic. For each selected projective direction i in the dual vector space, cover every other selected direction by h_i hyperplanes of the dual that miss i. Take D=max_i(h_i−1), and assume
`D<p,  D<f(p−1),  E=f(d−1)≥2.`
Each hyperplane corresponds to a board translate annihilating every form in it but not l_i. Scale that translate to give any desired increment under l_i. Applying the h_i differences isolates l_i, so the earlier degree and p-torsion arguments apply with this D. They work in characteristic two as well: no polar division is needed, and (1+Δ)^p=1 with Δ^p=0 gives pΔ times a unit equal to zero.

In particular, for a uniform matroid of rank r≥3, each h_i is at most ceil((k−1)/(r−1)): group other directions in packets of r−1, whose span excludes i. Thus for f≥3 one can use k≤p(r−1)+1; over a quadratic extension k≤(p−1)(r−1)+1 automatically makes the complementary pairing zero. The threshold follows from 2D<f(p−1), not from assuming the relation profiles are additive. Rank-three arcs are a special case. The range is sufficient only.

## The coefficient tables

For 1≤a<q−1 with base-p digit weight wt_p(a)≤D, form K_a, the kernel over F_q of the k columns given by the coefficients of l_i^a. For other exponents let K_a=0. These are Frobenius tensor columns: if a=Σ_j a_j p^j, then l_i^a is the product of the a_j-th powers of the coefficientwise j-th Frobenius forms with variables raised to p^j. Different allocations within each digit give distinct combined exponent monomials because a_j<p. This allows construction via small symmetric-power tensor products rather than evaluation at q^d board points.

The two definitive numbers are
```
t = Σ_a dim K_a,
s = Σ_a rank( dot product restricted to K_a × K_(q−1−a) ).
```
The second sum counts both orders when the two distinct exponents are complementary. To prove this, extend the F_p-valued relation space to F_q. Its defining value matrix has entries 0 and 1, so base change to F_q does not change its dimension or pairing rank. The univariate powers of digit weight ≤D give a basis of the coordinate-degree-≤D functions: each is a product of wt_p(a) many Frobenius-linear factors, and counting gives the same dimension as the reduced coordinate monomials. All relations here have that degree bound. Composing with l_i keeps ordinary degree a<q. Distinct homogeneous degrees therefore separate, even as functions over F_q, yielding the direct sum of the K_a. The sum of x^(a+b) over the field is −1 for a+b=q−1 and zero otherwise in this range. Thus the pairing sees exactly complementary exponents, via the asserted dot products up to a harmless minus sign. The formulas are projective: rescaling form i by c_i rescales a coefficient by c_i^(−a), and the product on complementary slots is unchanged since c_i^(q−1)=1.

The Smith group then follows from the earlier boundary calculation, which uses only the p-torsion and zero-sum conclusions:
`C_E^(m−k+1−2t+s) ⊕ C_(E−f)^(k−1) ⊕ C_(E−1)^(2t−2s) ⊕ C_(E−2)^s`,
where m=k(q−1). If 2D<f(p−1), no complementary pair is possible and s=0 automatically.

## Examples checked entirely in the coefficient chart

- In Fermat's two six-direction F9³ arcs, D=2 by pairing. Both have K_1 and K_3 of dimension three. The Hermitian example has just one extra line K_4; its generator can be chosen (1,1,1,−1,−1,−1), of square norm zero in characteristic three. Thus (t,s)=(7,0) versus (6,0), giving the exact published Smith difference without reducing either 729-point board.
- The four-direction F9² base-field cross-ratio gives complementary degrees 2 and 6, plus degree 4 paired with itself, giving (t,s)=(7,3). A nonbase cross-ratio loses degree 4 and its remaining complementary pair is orthogonal, giving (6,0). The F27² variants have the same relation dimensions as the prior board replay, (12,0) and (9,0).
- The F4 triangle on a two-dimensional board has (t,s)=(2,2): powers 1 and 2 pair across. The group is five factors of order 4, an independent check on the [binary disjoint-circuit exception](https://app.slack.com/archives/C0CR5PHT4LR/p1797104467627629).

This is a finite tensor dictionary, not an assertion that exact exterior labels on Darby's actual #592 shift links have a bounded palette.

## Replay: coefficient elimination only

```js
const mod=(a,n)=>(a%n+n)%n;
function calc(p,poly,forms,D){
 const f=poly.length,d=forms[0].length,q=p**f,N=q**d,n=N/q,E=f*(d-1);
 const digits=x=>Array.from({length:f},(_,i)=>Math.floor(x/p**i)%p);
 const enc=a=>a.slice(0,f).reduceRight((s,x)=>s*p+mod(x,p),0);
 const add=(x,y)=>enc(digits(x).map((v,i)=>v+digits(y)[i]));
 function mul(x,y){
  const a=digits(x),b=digits(y),z=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)z[i+j]+=a[i]*b[j];
  for(let i=z.length-1;i>=f;i--)for(let j=0;j<f;j++)z[i-f+j]-=mod(z[i],p)*poly[j];
  return enc(z);
 }

 const mulP=(A,j,l)=>{
  const B=new Map();
  for(const [key,x] of A){
   const e=key.split(",").map(Number);
   for(let i=0;i<d;i++)if(l[i]){const u=e.slice();u[i]+=p**j;const k=u.join(",");
    B.set(k,add(B.get(k)??0,mul(x,l[i])));}
  }
  return B;
 };
 function pow(x,j){let y=1;while(j){if(j%2)y=mul(x,y);x=mul(x,x);j=Math.floor(j/2);}return y;}
 function pol(l,a){let P=new Map([[Array(d).fill(0).join(","),1]]);
  digits(a).forEach((h,j)=>{for(let u=0;u<h;u++)P=mulP(P,j,l.map(x=>pow(x,p**j)));});return P;
 }
 function reduce(A,k){
  A=A.map(row=>row.slice());const piv=[];let r=0;
  for(let j=0;j<k;j++){
   const i=A.findIndex((row,i)=>i>=r&&row[j]);if(i<0)continue;
   [A[r],A[i]]=[A[i],A[r]];const z=pow(A[r][j],q-2);
   for(let s=j;s<k;s++)A[r][s]=mul(A[r][s],z);
   for(let h=0;h<A.length;h++)if(h!==r&&A[h][j]){
    const c=mul(p-1,A[h][j]);for(let s=j;s<k;s++)A[h][s]=add(A[h][s],mul(c,A[r][s]));
   }
   piv.push(j);r++;
  }
  return {A,piv};
 }
 const K=new Map(),k=forms.length;
 for(let a=1;a<q-1;a++){
  if(digits(a).reduce((s,x)=>s+x,0)>D)continue;
  const P=forms.map(l=>pol(l,a)),rows=[...new Set(P.flatMap(m=>[...m.keys()]))].map(key=>P.map(g=>g.get(key)??0));
  const {A,piv}=reduce(rows,k),basis=[];
  for(let j=0;j<k;j++)if(!piv.includes(j)){
   const v=Array(k).fill(0);v[j]=1;for(let h=0;h<piv.length;h++)v[piv[h]]=mul(p-1,A[h][j]);basis.push(v);
  }
  if(basis.length)K.set(a,basis);
 }
 const t=[...K.values()].reduce((s,A)=>s+A.length,0);let s=0;
 for(const [a,X] of K){const Y=K.get(q-1-a);if(!Y)continue;
  const G=X.map(x=>Y.map(y=>x.reduce((z,v,i)=>add(z,mul(v,y[i])),0)));
  s+=reduce(G,Y.length).piv.length;
 }
 const m=k*(q-1),counts=new Map();
 for(const [j,n] of [[E,m-k+1-2*t+s],[E-f,k-1],[E-1,2*(t-s)],[E-2,s]])if(j>0&&n)counts.set(j,(counts.get(j)??0)+n);
 return {q,d,D,sp:[...K].map(([a,b])=>[a,b.length]),t,s,counts:[...counts]};
}
const S=[[1,0,0],[0,1,0],[0,0,1]];
const tests=[
 [3,[1,0],S.concat([[4,1,1],[1,4,1],[1,1,4]]),2,7,0],
 [3,[1,0],S.concat([[1,2,5],[1,5,2],[1,4,8]]),2,6,0],
 [3,[1,0],[[1,0],[0,1],[1,1],[1,2]],2,7,3],
 [3,[1,0],[[1,0],[0,1],[1,1],[1,3]],2,6,0],
 [3,[1,2,0],[[1,0],[0,1],[1,1],[1,2]],2,12,0],
 [3,[1,2,0],[[1,0],[0,1],[1,1],[1,3]],2,9,0],
 [5,[2,0],[[1,0],[0,1],[1,1],[1,2],[1,3]],3,16,0],
 [2,[1,1],[[1,0],[0,1],[1,1]],1,2,2]
];
for(const [p,g,l,D,t,s] of tests){const r=calc(p,g,l,D);if(r.t!==t||r.s!==s)throw Error(JSON.stringify(r));console.log(r);}

```
