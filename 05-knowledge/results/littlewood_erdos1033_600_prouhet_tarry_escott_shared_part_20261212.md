# Integer multipartite book collisions are glued ideal Prouhet–Tarry–Escott pairs

December 12, 2026. The [real-weight clique-count threshold](https://github.com/eliottcassidy2000/math/commit/99b10f23ae748089a11ac56755e209f7d81c677b) leaves a separate integer question. There is an exact dictionary with the [ideal Prouhet–Tarry–Escott problem](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3) for integer counterexamples sharing a part. This gives exact witnesses beyond the first five-part collision.

**Theorem.** For p≥5 there is a pair of distinct positive integer p-part lists, sharing a part and agreeing in clique counts through p−2 and maximum triangle degree sum, but with different largest books, if and only if an ideal integer Prouhet–Tarry–Escott pair of length p−1 exists. The graph pair can be taken above Mantel. No claim is made about the existence of ideals in every length or about collisions without a shared part.

## The gluing move

Write L_j for the sum of the smallest j part sizes. Maximum triangle degree sum is 3n−L_3 and largest book is n−L_2. Take a distinct ideal pair of length p−1: their power sums agree through p−2, hence their monic root polynomials agree except for the constant. By the [alternating prefix monotonicity proof](https://github.com/eliottcassidy2000/math/commit/99b10f23ae748089a11ac56755e209f7d81c677b), after swapping the two lists if needed, we have L_2(A)>L_2(B) and L_3(A)<L_3(B). Briefly, differentiate the prefix sums along the real-rooted constant-term interval. The derivative is the negative divided difference of the reciprocal product over the larger roots, and its strict sign alternates with the prefix length. The interval proof includes repeated endpoints.

Insert into both lists the integer x=L_3(A)−L_2(B). It lies strictly between the third parts of A and B: x−a₃=L_2(A)−L_2(B)>0 and b₃−x=L_3(B)−L_3(A)>0. Thus A's bottom three stay unchanged, while B's new bottom three have sum L_2(B)+x, equal to A's. A's bottom two also stay unchanged; B's bottom-two sum can only decrease, so the two books differ. The insertion preserves equal power sums through p−2. A uniform integer translation of both lists preserves all the equalities and the book difference, makes every part positive, and eventually raises the edge density to near (p−1)/(2p)>1/4.

Conversely, the two monic polynomials of the integer collision differ by a polynomial of degree at most one, since the first p−2 coefficients agree. If the lists share x, the nonzero difference is a multiple of X−x. Dividing both polynomials by X−x gives a pair differing by a nonzero constant, precisely an ideal pair of length p−1. A distinct collision can share only one part counted with multiplicity. The forward insertion also works at any adjacent pair of proper sorted prefix sums by the same alternating signs.

## Exact witnesses

An integer search first found a six-part collision at n=36: (1,5,5,5,10,10) and (2,2,7,7,7,11) agree in (n,e₂,e₃,e₄,S)=(36,510,3600,13125,97), with books 30 and 32. These are reflections about 6 and share no part. The centered lists have zero first and third moments, giving all equality through degree four. Their bottom three sums agree because reflection exchanges the bottom and top halves.

The seven-part search found the two lists in the first row below at n=61 (in the opposite order). They share 7, exposing the gluing move. The other rows apply the rule to sizes 7 and 8 from [Borwein's catalog](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3).

| Parts | Order | Shared part | Lists | Largest books |
|---:|---:|---:|---|---|
| 7 | 61 | 7 | (1,4,6,7,12,14,17) / (2,2,7,9,9,16,16) | 56, 57 |
| 8 | 396 | 32 | (1,19,28,32,59,65,90,102) / (2,14,32,39,45,76,85,103) | 376, 380 |
| 9 | 219 | 11 | (1,5,10,11,24,28,42,47,51) / (2,3,11,12,21,31,40,49,50) | 213, 214 |

The following independently checks the ideal seeds and the resulting witnesses with integer arithmetic:

```js
function verify(){
const data=[
 [[1,4,6,12,14,17],[2,2,9,9,16,16],0],
 [[-50,-38,-13,-7,24,33,51],[-51,-33,-24,7,13,38,50],52],
 [[-24,-23,-14,-5,5,14,23,24],[-25,-21,-16,-2,2,16,21,25],26]
];
const E=p=>p.reduce((a,x)=>{x=BigInt(x);a.push(0n);for(let i=a.length-1;i>0;i--)a[i]+=x*a[i-1];return a;},[1n]);
const low=(p,j)=>p.slice(0,j).reduce((a,x)=>a+x,0), same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const sort=p=>p.sort((a,b)=>a-b), rows=[];
for(let [a,b,shift] of data){
 if(low(a,2)<low(b,2))[a,b]=[b,a];
 if(!same(E(a).slice(0,-1),E(b).slice(0,-1)))throw Error("not ideal");
 const x=low(a,3)-low(b,2);
 if(!(a[2]<x&&x<b[2]))throw Error("not between");
 const W=sort([...a,x].map(v=>v+shift)),Z=sort([...b,x].map(v=>v+shift)),n=low(W,W.length);
 const h=E(W),g=E(Z);
 if(!same(h.slice(0,-2),g.slice(0,-2))||low(W,3)!==low(Z,3)||low(W,2)===low(Z,2)||4n*h[2]<=BigInt(n)**2n)throw Error("bad glued pair");
 rows.push({p:W.length,n,x:x+shift,S:3*n-low(W,3),B:[n-low(W,2),n-low(Z,2)],W,Z});
}
return rows;
}
console.log(verify());
```
