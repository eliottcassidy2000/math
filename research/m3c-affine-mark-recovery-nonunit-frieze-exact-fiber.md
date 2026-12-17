# Exact cost of recovering the M3c affine mark from a nonunit frieze

The [archived M3c runner](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md) uses literal score columns with one row equal to 1. The [marked-pivot lift](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md) instead counts all determinant frames with that pivot. These aren't just two counting conventions: most of the latter frames cannot acquire the affine row by **any** common change of basis. The count below separates recovering a frame from recovering the marked affine chart (and the affine return in the cycle-semiring version of MC3).

Let R=Z/p^e, let the signed edge readings be a fixed score difference D_ij=z_j−z_i, and write v_i∈R² for an ordered determinant frame with det(v_i,v_j)=D_ij. This uses the equivalent runner columns (1,z_i), with the opposite sign convention from (z_i,1). Say a frame is affine-markable if there is a common covector ℓ with ℓ(v_i)=1 at every vertex. This is equivalent to a common SL₂ basis change making the first row 1; a covector taking the value 1 is primitive and can be completed to a determinant-one change of basis.

Choose a named minimum-valuation pivot D_12=δ=p^a u, where u is a unit and a<e. All z_i−z_1 are therefore divisible by p^a.

## A pinned pivot: either zero or one affine completion

First test whether the two pivot columns alone admit a common ℓ. If the first column is nonprimitive, the answer is already no. Otherwise send it to (1,0) by SL₂ and write the second column as (r,δ). The pivot is affine-markable iff 1−r∈δR, because the possible covectors are (1,t) with r+tδ=1. When this holds, use one such covector as the first row of a shear and get the marked pivot (1,0),(1,δ).

For each remaining vertex, the two pivot edges now give exactly

    v_i = (1+p^(e−a)k_i, z_i−z_1),    k_i in Z/p^a.

Every such family satisfies all the other named edge readings: the correction terms pair with second coordinates divisible by p^a and vanish modulo p^e. But every covector satisfying the marked pivot has the form (1,p^(e−a)t), and it reads **the same** 1+p^(e−a)k_i on vertex i. Thus the common affine row exists iff **each k_i is zero**, regardless of which covector was chosen for the pivot. For a markable pivot, exactly **one out of p^(a(n−2))** determinant completions is affine-markable, and that unique completion has p^a valid covectors. If the pivot itself is unmarkable there are zero affine completions even though the determinant lifts still exist.

For the associated simplex of vertex subsets containing the marked edge, every subset of the remaining vertices can be *exactly* the set that still admits the affine row: set k_i=0 for the retained vertices, nonzero elsewhere. For a>0 the number of completions with exactly s affine-compatible extra vertices is binom(n−2,s)(p^a−1)^(n−2−s). This distinguishes recovering all edges from recovering the affine data on their faces. For example mod 8 with a=2, take (1,0),(1,4) and the third column (r,0) for r=1,3,5,7. All have the same three determinants, but only r=1 allows the affine mark.

## Free pivot and determinant-one gauge

The number of primitive first columns is p^(2e)−p^(2e−2). In their normalized frame, each r∈1+δR is available, giving p^(e−a) affine-markable second columns. Each then admits one affine-markable full completion. Consequently the number of affine-markable frames is exactly

    |SL₂(R)|/p^a = (p^(2e)−p^(2e−2)) p^(e−a).

These frames form one orbit: normalizing the covector and sending the first column to (1,0) gives the unique frame (1,z_i−z_1). Its stabilizer is the group of upper shears with shear parameter annihilating δ, of order p^a. By the free-pivot determinant count, the total number of frames is

    |SL₂(R)| · p^(a(n−2)) · Σ_(t=0)^a p^(−t).

Indeed a first column of content t has p^(2(e−t))−p^(2(e−t−1)) choices, and its determinant functional has p^(e+t) preimages of δ for t≤a. Thus the fraction of all determinant frames admitting the M3c affine mark is

    1 / [p^(a(n−1)) Σ_(t=0)^a p^(−t)].

When a=0 this is 1. If the entire edge form is zero (so there is no nonzero pivot), an affine-markable frame must consist of equal copies of one primitive column; the count is instead p^(2e)−p^(2e−2). Over a composite modulus, both existence and counts for prescribed determinant data combine by CRT, using this zero case wherever needed.

The comparison is about labelled realizations before projection. It doesn't realize the physical Mondrian seam, and it doesn't identify MC₃ optimization with M3c or with the cycle-semiring return.

## Replay

~~~js
for(const [p,e] of [[2,2],[2,3],[3,2]]){
 const q=p**e,U=Array.from({length:q*q},(_,t)=>[t%q,Math.floor(t/q)]);
 const mod=x=>(x%q+q)%q,det=(x,y)=>mod(x[0]*y[1]-x[1]*y[0]),dot=(L,x)=>mod(L[0]*x[0]+L[1]*x[1]);
 for(let a=0;a<e;a++){
  const d=p**a;let good=0,all=0;
  for(const x of U)for(const y of U)if(det(x,y)===d){
   const L=U.filter(l=>dot(l,x)===1&&dot(l,y)===1);
   for(const v of U)if(det(x,v)===mod(2*d)&&det(y,v)===d){
    all++;if(L.some(l=>dot(l,v)===1))good++;
   }
  }
  const S=(q*q-(q/p)**2)*q;
  const tot=d*Array.from({length:a+1},(_,i)=>S/p**i).reduce((x,y)=>x+y,0);
  if(good!==S/d||all!==tot)throw Error([p,e,a,good,all]);
 }
}
~~~
