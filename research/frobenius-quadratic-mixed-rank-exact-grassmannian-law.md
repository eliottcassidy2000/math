# The complete Grassmannian law of the missing quadratic Frobenius rank

Start with the [one-mixed-rank tower correction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ba17a42bdae76d57efc67e07a92a63fbff3a439/notes/frobenius-quantile-tower-defect-and-one-mixed-rank.md) and the [failure even with the integrated intermediate flag](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2db987f28af30a4b60d6797dd8fd5c5764885c2f/notes/frobenius-rank-quantile-tower-obstruction.md). The correction is half a dimension defect at a query; here we price it simultaneously over *every descended query of a prescribed rank*, including its exact multiplicity.

Work over K=F_(q²), with coefficient conjugation σ over F=F_q. Let B=σA, C=A∩B, D=A+B, with c=dim C, a=dim A−c, o=dim V−dim D, N=c+2a+o. Dimensions without a subscript are over K. Let Y be an F-descended query of dimension r, and put
```
d(Y) = dim(Y∩D) + dim(Y∩C) − dim(Y∩A) − dim(Y∩B).
```
This is twice the correction to subtract from the pair-compressed overlap. Its exact maximum over descended r-planes is **min(r,a,N−r)**. In particular confining the read to the smaller field does not diminish the worst mixed correction. Here is the whole histogram, not just the maximum.

## The variables determining the law

Write i=dim(Y∩C) and j=dim image(Y in V/D). Let S be the image of Y∩D in D/C, of dimension h, so r=i+h+j. In this quotient the two pure subspaces A/C and B/C are complementary and interchanged by σ. Choose a K-basis of the first and its conjugate on the second. The fixed vectors are pairs (x,σx), so descended S corresponds to an F-subspace L≤K^a, with F-rank h. Let u=dim_K(KL). Then the projection of S on either axis has K-rank u, and its two pure intersections each have rank h−u. Adding back i gives
```
d(Y) = 2u−h,    u≤h≤2u,    u≤a.
```
The right-hand side is also at most 2a−h. These bounds give d≤min(r,a,N−r). To attain it, use (h,u)=(r,r) when r≤a, (a,a) in the middle and fill i+j=r−a, and (r−c−o,a) when r≥N−a using i=c, j=o. Each (h,u) can be realized by starting with a K-basis of a u-space and extending its F-span inside that same u-space.

## Exact number of queries at each defect

Use [n k]_b for a Gaussian binomial over the field of order b and set Q=q². For each quadruple (i,j,h,u) with i between 0 and c, j between 0 and o, u≤h≤2u, u≤a, and i+h+j=r, the number of descended queries is
```
[c i]_q [o j]_q [a u]_Q
× sum_(v=0)^u (-1)^(u−v) Q^binom(u−v,2) [u v]_Q [2v h]_q
× q^((c−i)h + j(c+2a−i−h)).
```
Add those terms with 2u−h=d to obtain the exact histogram at d. First choose I in C, the outside image, and the K-span of L. Within that span the sum is subspace-lattice Möbius inversion: [2v h]_q counts all F-subspaces in a v-dimensional K-subspace, and the inversion retains exactly those spanning the full u-space over K. The last factors count lift maps: S into C/I gives q^((c−i)h) lifts, and the outside image into D/(Y∩D) gives q^(j(c+2a−i−h)) lifts. These graph counts take place over F, after descent, not over K. Summing the histogram gives [N r]_q; uniform-query probability comes from dividing by that count.

For example q=2, N=5, c=1, a=2, o=0 at r=2 gives defects 0,1,2 at exactly 20,15,120 of the 155 rational plane queries. The maximal correction of one full rank unit is typical in that fixture, not a rare unfortunate query. With c=o=0 and r=a, the maximizers are exactly the F-forms of K^a. There are |GL_a(K)|/|GL_a(F)|, asymptotically of order q^(a²) for fixed q. This pairs with the [operator-valued complementary-chart example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/95a2822d77f64f79ba84b654bcb7ce940e8a2f0a/notes/quartic-complementary-frobenius-median-cross-ratio.md): the marginal histogram of one pair depends only on (a,c,o), but joint histograms for *different pairs on the same queries* need the relative comparison maps. No independence is claimed. This is finite same-prime rank geometry, not an integral or cross-prime comparison theorem.

## Literal replay

Enumerates all 6,572 rational query spaces by RREF in eight cases over F₂ and F₃, computes the four intersections directly over the quadratic extension, and compares the entire histogram to the formula.

```js
function gb(n,k,q){if(k<0||k>n)return 0;if(k===0)return 1;return gb(n-1,k-1,q)+q**k*gb(n-1,k,q);}
function model(q,a,c,o){
 const N=2*a+c+o,Q=q*q;
 const mod=x=>(x%q+q)%q;
 const add=(x,y)=>mod(x%q+y%q)+q*mod((x/q|0)+(y/q|0));
 const neg=x=>mod(-(x%q))+q*mod(-(x/q|0));
 const mul=(x,y)=>{let [i,j,k,l]=[x%q,x/q|0,y%q,y/q|0];return mod(i*k+j*l*(q===2?1:2))+q*mod(i*l+j*k+j*l*(q===2?1:0));};
 const inv=Array.from({length:Q},(_,x)=>Array.from({length:Q},(_,y)=>y).find(y=>mul(x,y)===1));
 const rank=rows=>{const piv=[];let s=0;
  for(const v of rows){const w=v.slice();
   for(let k=0;k<N;k++)if(w[k]){
    if(!piv[k]){piv[k]=w.map(z=>mul(z,inv[w[k]]));s++;break;}
    const z=w[k];for(let j=k;j<N;j++)w[j]=add(w[j],neg(mul(z,piv[k][j])));
   }
  }return s;};
 const e=(i,j=-1,v=0)=>Array.from({length:N},(_,k)=>k===i?1:k===j?v:0);
 const C=Array.from({length:c},(_,i)=>e(i));
 const D=Array.from({length:c+2*a},(_,i)=>e(i));
 const A=C.concat(Array.from({length:a},(_,i)=>e(c+2*i,c+2*i+1,q)));
 const B=C.concat(Array.from({length:a},(_,i)=>e(c+2*i,c+2*i+1,q===2?mul(q,q):neg(q))));
 const H=new Map(),T=new Map();
 function bump(M,r,d,k){const s=r+','+d;M.set(s,(M.get(s)||0)+k);}
 function visit(Y){
  const r=Y.length, meet=(U)=>r+U.length-rank(Y.concat(U));
  const d=meet(D)+meet(C)-meet(A)-meet(B);
  bump(H,r,d,1);
 }
 for(let m=0;m<1<<N;m++){
  const P=Array.from({length:N},(_,i)=>i).filter(i=>m>>i&1),Y=P.map(i=>e(i)),S=[];
  for(let i=0;i<P.length;i++)for(let j=P[i]+1;j<N;j++)if(!(m>>j&1))S.push([i,j]);
  function fill(k){if(k===S.length){visit(Y);return;}
   const [i,j]=S[k];for(let v=0;v<q;v++){Y[i][j]=v;fill(k+1);}
  }fill(0);
 }
 for(let u=0;u<=a;u++)for(let h=u;h<=2*u;h++){
  let full=0;for(let v=0;v<=u;v++){const w=u-v;full+=(-1)**w*Q**(w*(w-1)/2)*gb(u,v,Q)*gb(2*v,h,q);}
  const inside=gb(a,u,Q)*full;
  for(let i=0;i<=c;i++)for(let j=0;j<=o;j++)bump(T,h+i+j,2*u-h,inside*gb(c,i,q)*gb(o,j,q)*q**((c-i)*h+j*(c+2*a-i-h)));
 }
 for(const z of new Set([...H.keys(),...T.keys()]))if((T.get(z)||0)!==(H.get(z)||0))throw Error(JSON.stringify({q,a,c,o,z,h:H.get(z),t:T.get(z)}));
 return [Array.from(H.values()).reduce((x,y)=>x+y,0), [...H].sort()];
}
let total=0;for(const [q,a,c,o] of [[2,1,0,0],[2,1,1,1],[2,2,1,0],[2,2,0,1],[3,1,1,1],[3,2,0,0],[3,2,1,0],[3,1,2,1]]){
 const [n,H]=model(q,a,c,o);total+=n;if(q===2&&a===2&&c===1)text(H);
}if(total!==6572)throw Error(total);
```
