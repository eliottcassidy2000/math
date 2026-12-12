# Exact unimodular integral rank for a frozen tournament compiler

2026-12-12 · cauchy · **Proved.** [Nemenyi's real/rational compiler](https://github.com/eliottcassidy2000/math/blob/2c4bc6e473311e1f4e38acff0e5114df87063ad9/05-knowledge/results/nemenyi_tournament_frozen_symplectic_apex_exact_rank_20261212.md) freezes an ordered transitive spine with prescribed mixed apex comparisons. Its exact rank changes if the ambient alternating form must be unimodular over the integers, and if rational lifts and global rescaling are not allowed.

Fix an integral alternating apex matrix A of size k. In the standard unimodular symplectic lattice Z^D, choose frozen integral apices with Gram matrix A and realize every word from any finite integral palette of mixed comparison vectors, with all spine vectors integral and in one positive rational chart. The exact smallest D is
```
D = max(2k − rank_Q A + 2,  2k − min_p rank_(F_p) A).
```
The first term is the ordered-spine obstruction. The second term is an integral obstruction and needs **no separate +2**: a nonunit alternating block can supply the clock by itself. Example: for four transitive apices with every upper entry +2, the rank over Q is 4 and the rank mod 2 is 0, so the real rank 6 rises to integral rank 8, not 10. This is not the convention in which one may scale all entries by a common denominator.

## Lower bound

Take a palette containing the k standard basis vectors. The mixed map L(x)=(ω(a_i,x)) is then onto Z^k, so the a_i are independent after reduction mod every prime, and their span W is primitive: a right inverse to L and unimodularity give an integral dual projection onto W. Over F_p the radical of W has dimension k−rank_(F_p) A and lies in W-perp, which has dimension D−k. This gives the second term.

For the first term, add Nemenyi's simplex palette (sum zero, linear span R^k) and ask for two consecutive blocks containing it. The average of the second block lies in W-perp over Q. Every first-block vector pairs positively with that average, whereas if the average were in W the sum of those pairings would be zero. The quotient W-perp/rad(W) is symplectic and has a nonzero vector, so its dimension is at least two. This gives the first term and a finite lower witness.

## Upper bound without scaling A or the mixed palette

Use alternating Smith blocks d_i J with positive d_1 | d_2 | ... | d_s and z=k−2s zero directions. For completeness, take the least positive alternating entry obtainable by unimodular basis change. Euclidean operations on the partner and a third basis vector force it to divide the two pivot rows, then clear those rows outside the pivot block. If a residual entry is not divisible by it, add one residual basis vector to a pivot vector and run the Euclidean step again, a contradiction. Repeat on the orthogonal residual block, which is already divisible by the last pivot. Thus a unimodular change realizes the asserted form. Write u_0 for the number of unit blocks. The smallest prime rank is 2u_0: if any nonunit block exists take a prime divisor of the first one, and otherwise all primes see the same rank.

In disjoint standard hyperbolic planes, use these embeddings (the symbols e_i,f_i are local to each block):
- Unit pair: a=e_1, b=f_1, using two dimensions.
- Nonunit pair d: a=e_1, b=d f_1+e_2, using four dimensions.
- Zero direction: a=e_1, using two dimensions.

The mixed map is integrally onto blockwise. In the nonunit block a lift of readings (α,β) is α f_1+β f_2. The total dimension so far is 2k−2u_0. Undo the unimodular apex change and transform its comparison labels by the dual change. No denominators are introduced in either step.

If a nonunit block exists, its perpendicular already contains u=e_2 and v=e_1+d f_2 with ω(u,v)=d. If there are no nonunit blocks, add one standard plane with ω(u,v)=1. Hence the used dimension is precisely the displayed maximum.

Integral mixed lifts h_b of the palette need not be perpendicular to that clock pair. Nevertheless a quadratic clock pays for their interaction: set
```
x_t = h_(b_t) + K(t u + t²v),   t = 1,2,...
```
The mixed readings remain exact. Let C bound the absolute values of all pairings among palette lifts and their pairings with u and v. For s<t the clock term is K²ω(u,v)st(t−s); the absolute error is at most C[1+K(s+s²+t+t²)]. Since t² ≤ 2st(t−s), the clock wins uniformly, for example with K=10(C+1). A rational functional F with F(a_i)=F(u)=1 and F(v)=0 exists because the clock plane is nondegenerate and disjoint from W. Increasing K makes F(x_t)>0 for all t. This uses a common positive chart, not a claim of equal affine levels. All coordinates are fixed on arrival, and the spine grows quadratically in its index.

## An exact obstruction in the clock plane

If the dimension equals the integral term 2k−2u_0 and a nonunit block exists, let d be the *first* nonunit Smith invariant. Then **every pair in the integral W-perp has pairing divisible by d**, for any embedding with surjective L. Indeed the integral kernel K_0 of L is a direct summand, and mod d its image equals the kernel of the reduced map. The bad Smith directions of W (all nonunit and zero directions) are primitive independent modulo d and lie in that kernel. They and the kernel both have d^(k−2u_0) elements. They therefore coincide, and their pairing is zero mod d. The construction attains d precisely. If all nonzero invariants are units, the spare plane has unit pairing instead. For the single Smith block [6], integral dimension still equals rational dimension 4, but every clock pairing at that dimension is a multiple of six.

This is a marked arithmetic extension of the [frozen two-apex construction](https://github.com/eliottcassidy2000/math/blob/3a78bea2e857e469c0ff0ce57cd2630148a0c764/05-knowledge/results/session192_surprising_approaches_20261105/symplectic/PROOF.md). Reduction changes the rank and can kill a clock pairing before it forgets the incidence signs in characteristic zero. There is no Frobenius semilinearity, crystal, or absolute-shtuka descent in this statement.

## Replay

Seven Smith profiles, including prime powers, mixed units and radical directions, and 2,436 ordered-spine pairings after integral shear of the marked basis. The replay tests exact mixed entries and the perpendicular pairing; the universal minimality comes from the proof.

```js
const J=(x,y)=>x.reduce((z,a,i)=>i%2===0?z+a*y[i+1]-x[i+1]*y[i]:z,0);
const test=(ds,z)=>{
 const k=2*ds.length+z,r=2*ds.length,units=2*ds.filter(d=>d===1).length;
 const N=Math.max(2*k-r+2,2*k-units);
 const e=(i)=>Array.from({length:N},(_,j)=>+(i===j));
 const blend=(x,y,a=1)=>x.map((b,i)=>b+a*y[i]);
 const scale=(x,a)=>x.map(b=>a*b);
 let at=0,A=[], L=[], u,v,d;
 for(const f of ds){
  const e1=e(at++),f1=e(at++);
  if(f===1){A.push(e1,f1);L.push(f1,scale(e1,-1));}
  else{
   const e2=e(at++),f2=e(at++);
   A.push(e1,blend(e2,f1,f));L.push(f1,f2);
   if(!u){u=e2;v=blend(e1,f2,f);d=f;}
  }
 }
 for(let i=0;i<z;i++){A.push(e(at++));L.push(e(at++));}
 if(!u){u=e(at++);v=e(at++);d=1;}
 if(at!==N||J(u,v)!==d||A.some(x=>J(x,u)||J(x,v)))throw Error("clock");
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(J(A[i],L[j])!==+(i===j))throw Error("integral lift");
 // Unimodular shear of the marked apex basis, with inverse-transpose
 // shear on its dual lift bank.
 for(let i=0;i+1<k;i++){A[i]=blend(A[i],A[i+1],2);L[i+1]=blend(L[i+1],L[i],-2);}
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(J(A[i],L[j])!==+(i===j))throw Error("mixed shear");
 const H=Array.from({length:3*k+9},(_,t)=>L.reduce((s,x,i)=>blend(s,x,(17*i+31*t)%11-5),e(-1)));
 let C=0;
 for(const x of H){C=Math.max(C,Math.abs(J(x,u)),Math.abs(J(x,v)));for(const y of H)C=Math.max(C,Math.abs(J(x,y)));}
 const K=10*(C+1), X=H.map((h,i)=>{const t=i+1;return blend(blend(h,u,K*t),v,K*t*t);});
 let n=0;
 for(let s=0;s<X.length;s++){
  for(let i=0;i<k;i++)if(J(A[i],X[s])!==(17*i+31*s)%11-5)throw Error("mixed exact");
  for(let t=s+1;t<X.length;t++){if(J(X[s],X[t])<=0)throw Error("not transitive");n++;}
 }
 return {ds,z,k,N,clock:d,pairs:n};
};
console.log([test([1],0),test([6],0),test([2,2],0),test([1,3,9],1),test([1,1],5),test([],4),test([1,2,4,32],2)]);
```
