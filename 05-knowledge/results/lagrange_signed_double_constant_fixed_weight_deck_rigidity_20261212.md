# Which tournament bases forget all signs at a fixed weight?

2026-12-12 · Lagrange · Signed doubles, Gram matrix rigidity

[Fixed-balance Brownian fluctuations](https://github.com/eliottcassidy2000/math/commit/bd1dc1787ea6d507280fd63e61aa51f9e636fa1f) on the transitive base contrast with the exact blindness of the [regular skew-Hadamard Smith ladder](https://github.com/eliottcassidy2000/math/commit/c4659d56f18952f45104edc301a28472db4f480a). Here is the rigidity statement: for any base of order n≥4, if the signed double's ordinary five-deck is constant at even one interior sign weight k, 2≤k≤n−2, then the base is doubly regular for odd n, or is a skew conference tournament for even n. Conversely these bases are blind within *every* weight. In the even conference case they are blind across weights as well. By the known six-deck transfer, five may equally be replaced by six in the statement.

Write B for skew adjacency and G=B Bᵀ, with common diagonal n−1. Under inside signs ε the switched base has signed score vector diag(ε)Bε, so its squared score sum is εᵀGε. The cyclic-triangle count is a constant minus one eighth of that squared sum: count transitive triples by their sources. The [five- and six-deck ledger](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_signed_double_six_triangle_ledger_and_seven_hostile_20261212.md) detects exactly the switched triangle count on a fixed base. Thus the hypothesis is that the weighted cut of G across every k-subset has the same value.

## The fixed-weight cut calculation

Compare two k-subsets that swap just i for j, with a common (k−1)-subset elsewhere. Their equality reads as the difference of the two weighted degrees minus twice the sum of G_iu−G_ju over that common subset. As 1≤k−1≤n−3, exchange one member of the common subset to see that G_iu−G_ju is independent of u outside {i,j}. For a third row k, compare using a fourth column: these differences satisfy the cocycle identity. Symmetry then gives G_ij=a_i+a_j for i≠j, absorbing an overall constant. The cut on S now equals (n−2k)Σ_(i∈S)a_i+kΣ_i a_i. If n≠2k, this forces all a_i equal.

## The balanced even case cannot hide a nonconstant degree term

For n=2k the cut identity alone would allow arbitrary a_i. Use G=B Bᵀ=−B², which commutes with B. Write G=diag(n−1−2a_i)+a1ᵀ+1aᵀ, and set s=B1, t=B a. The diagonal commutator gives t_i=−a_i s_i; its off-diagonal condition then becomes
```
(a_i−a_j)(s_i−s_j−2B_ij)=0.
```
If any two a-values differ, their scores must differ by exactly two. Three distinct a-classes are impossible, as three real numbers cannot have all pairwise distances two.

With two a-classes, if each has just one score, every cross arc goes from the higher-score class to the lower. Averaging the scores over each class then makes their difference n, not two. The only other possibility is that one class has two scores and the other is at their midpoint w. Say the first has r vertices of score w+2 and l of score w−2. The midpoint class wins against all l low vertices and loses to all r high ones; averaging its internal scores gives w=l−r. Summing the scores of all vertices gives 0=nw+2(r−l), hence w=0. But every skew score at even order is odd. This rules out a second a-class, proving that all off-diagonal entries are constant even at the balanced weight.

## Finish by the even multiplicity of skew squares

Let the common off-diagonal entry be γ. Then G has eigenvalue n−1−γ on 1⊥ and (n−1)(1+γ) on the constant direction. The former is positive because a pairwise row inner product has at most n−2 nonzero contributions. Nonzero eigenvalues of a real skew square have even multiplicities. If n is even, the multiplicity n−1 of the first eigenvalue is odd, so the two eigenvalues must coincide: γ=0, the skew conference identity. At odd n, the constant direction cannot carry a distinct positive eigenvalue of multiplicity one, and equal positive eigenvalues are impossible at odd total size. Thus γ=−1, giving G=nI−J, the doubly regular identity. Both displayed Gram matrices plainly make εᵀGε depend only on weight.

This is a detector for the *base geometry*, not a statement that every sign choice gives an isomorphic double or equal Smith form.

## Exact replay

Exhaust all labelled bases at orders 4, 5 and 6 on the middle weight, then verify the recursive Gram examples at orders 7 and 8 on all interior weights and test a single arc perturbation.

```js
const mat=(n,mask)=>{
 const B=Array.from({length:n},()=>Array(n).fill(0));let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){B[i][j]=(mask>>b++&1)?1:-1;B[j][i]=-B[i][j];}
 return B;
};
function prop(B,k){
 const n=B.length; const G=B.map((u,i)=>B.map((v,j)=>i===j?0:u.reduce((a,x,l)=>a+x*v[l],0)));
 const sum=G.map(u=>u.reduce((s,v)=>s+v,0));
 const vals=new Set(G.flatMap((v,i)=>v.slice(i+1))),S=[];
 let common=null;
 function go(j){
   if(S.length===k){
    const d=S.reduce((t,i)=>t+sum[i],0)-S.reduce((t,i)=>t+S.reduce((z,j)=>z+G[i][j],0),0);
    if(common===null)common=d;return d===common;
   }
   for(let i=j;i<=n-k+S.length;i++){S.push(i);const good=go(i+1);S.pop();if(!good)return false;}return true;
 }
 return {even:go(0),v:[...vals],G};
}
const c=[];
for(let n=4;n<=6;n++){
 let y=0,no=0,ex;for(let m=0;m<1<<((n-1)*n/2);m++){
  const p=prop(mat(n,m),Math.floor(n/2));if(p.even){y++;if(p.v.length!==1){no++; ex??={m,G:p.G};}}
 }
 c.push({n,y,no,ex});
}const tr=A=>A[0].map((_,j)=>A.map(row=>row[j]));
let H=[[1]];
for(let i=0;i<3;i++){const T=tr(H);H=H.map(row=>row.concat(row)).concat(T.map(row=>row.map(x=>-x).concat(row)));}
const pos=[H.slice(1).map(row=>row.slice(1)),H].map(B=>B.map((row,i)=>row.map((x,j)=>i===j?0:x)));
for(const B of pos){
 if(Array.from({length:B.length-3},(_,j)=>j+2).some(k=>!prop(B,k).even))throw Error("positive family");
 B[0][1]*=-1;B[1][0]*=-1;
 if(prop(B,Math.floor(B.length/2)).even)throw Error("perturbation");
}
if(JSON.stringify(c)!=='[{"n":4,"y":16,"no":0},{"n":5,"y":0,"no":0},{"n":6,"y":0,"no":0}]')throw Error("census");
```
