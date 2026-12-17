# A fixed integer thirteen-clock keeps signs, ternary brackets, and runner scores

The [cyclic thirteen real/rational gap](https://github.com/eliottcassidy2000/abstract-structures/blob/fc4fdef13bef4edd5100f5173fe5891867df8c2c/concepts/guarded-computation/cyclic-thirteen-frieze-real-three-plane-rational-six-plane-gap.md) requires exact translation symmetry on the *weights*. Drop only that requirement and one fixed integer table achieves all four other goals simultaneously:

- exact rank six (three determinant planes);
- all thirteen centered runner scores zero over the integers;
- all 78 real arrow signs unchanged;
- every bracket still exactly its original ±1 residue modulo 3.

In particular the same integer chart splits into three planes at every ternary precision. This is not a sparse edit: it supplies a complement to the [ten-edge mod-9 optimum](https://github.com/eliottcassidy2000/math/blob/ed2b41d223747fc7e5dd8675c21b5cca8f2277c4/research/cyclic-thirteen-score-preserving-ternary-exact-ten.md), which enforces score conservation and the first digits but need not retain the real signs.

## General simultaneous realization principle

Let A₀ be an alternating table over F_p of rank 2r with all row sums zero. Suppose the desired strict sign pattern has a real alternating realization of rank 2r with row sums zero. Use standard alternating form J to write the two tables as X₀ᵀ J X₀ and X∞ᵀ J X∞, with 2r-row frames having full row rank in their respective fields. Both frames are centered: since the tables annihilate the all-ones vector, surjectivity and nondegeneracy imply the frame column sums themselves are zero. Choose large N≡1 mod p. At every column except the last, choose integer entries congruent to the entries of X₀ and within p/2 of N X∞. Put the last column equal to the negative sum of the others. It has the correct residue and its approximation error is bounded independent of N. Then Xᵀ J X/N² approaches the real table, so for large N it gets every strict sign right. The unscaled form is already integral and has the correct reduction, centered scores, and rank exactly 2r (by reduction for the lower bound). Its relevant unit pivots over Z_p split it into precisely r planes at every precision.

This principle separates one fixed lift from merely having two independently adjustable local constructions. It does not guarantee a chart fixed under any nontrivial label symmetry; the thirteen-clock example proves such a stronger claim false.

## Small explicit certificate

The first 6-by-6 alternating block of the real chart with weights ((3+√13)/2,1) on the two positive step orbits gives a convenient anchored frame. Scale it by 4 and round inside the prescribed congruence classes. Scale and round the corresponding coefficient columns by 4, forcing the last column by exact centering. The following verifies the result over integers without using floating point. The smallest nonzero magnitude is 22; the largest is 220.

~~~js
const P=[[0,13,-4,13,-13,-4],[-13,0,13,-4,13,-13],[4,-13,0,13,-4,13],[-13,4,-13,0,13,-4],[13,-13,4,-13,0,13],[4,13,-13,4,-13,0]];
const U=[[4,0,0,0,0,0,-4,9,-13,17,-17,13,-9],[0,4,0,0,0,0,-9,17,-21,26,-22,13,-8],[0,0,4,0,0,0,-8,9,-9,13,-8,4,-5],[0,0,0,4,0,0,-5,4,-8,13,-9,9,-8],[0,0,0,0,4,0,-8,13,-22,26,-21,17,-9],[0,0,0,0,0,4,-9,13,-17,17,-13,9,-4]];
const mod=x=>(x%3+3)%3;
const D=new Set([1,3,7,8,9,11]);
const C=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>
 U.reduce((s,v,k)=>s+v[i]*P[k].reduce((t,x,l)=>t+x*U[l][j],0),0)));
for(let i=0;i<13;i++){
 if(C[i].reduce((s,x)=>s+x,0)!==0)throw Error("score");
 for(let j=0;j<13;j++){
  const x=i===j?0:D.has((j-i+13)%13)?1:-1;
  if(Math.sign(C[i][j])!==x||mod(C[i][j]-x))throw Error("sign or residue");
 }
}
function pf(L){
 if(!L.length)return 1;
 const [i,...J]=L;
 return J.reduce((s,j,k)=>s+(-1)**k*C[i][j]*pf(J.filter(x=>x!==j)),0);
}
if(mod(pf([0,1,2,3,4,5]))===0)throw Error("rank below six");
if(Math.max(...C.flat().map(Math.abs))!==220)throw Error("height");
~~~

An exact rank-six chart cannot simultaneously preserve the original first bracket digit at prime 13: that first-digit table already has rank ten. The theorem is a simultaneous real-and-ternary lift only, not a joint finite-precision 3/13 repair or an absolute-shtuka construction.
