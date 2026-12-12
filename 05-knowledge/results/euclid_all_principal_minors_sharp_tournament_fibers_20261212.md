# All principal minors retain the worst tournament ambiguity

The [rooted quartet result](https://github.com/eliottcassidy2000/math/commit/f58da82ba4be4991d91e229200fa9589ea7a770d) yields the same sharp bound for the whole labeled principal-minor profile of a skew tournament sign matrix S, up to vertex switching and reversal. Even the labeled characteristic polynomials of *all* principal submatrices cannot distinguish more: their coefficients are sums of the same minors, and their constants recover those minors.

For n>=4:
- The switch-transitive profile (all even minors 1 and all odd minors 0) has (n-1)!/2 classes.
- Every other realizable profile has at most (n-3)! classes.
- The only nontrivial maximizing profiles are indexed by a fixed labeled triple C: an even minor is 9 if its index set contains C, and 1 otherwise. Odd minors are always zero.

## Why the quartet bound is already sharp

If every quartet determinant is 1, fix any root, switch it to dominate, and use the rooted read to see that the rest is transitive. This proves the first bound, with every even Pfaffian equal to 1 in the total order: the alternating expansion on the first row has one more + than -.

Otherwise choose a root belonging to a quartet of determinant 9. The rooted result gives an upper bound (n-3)! regardless of additional reports. For equality, its rooted report must be either a single marked trio or the full star on a fixed pair. For a single marked trio C not including the root, every other quartet has determinant 9 exactly when it contains C: the three vertices of C form a module, and any quartet not containing it is transitive in this gauge. In the rooted star case, put C equal to the root together with the marked pair u,v. All quartets through that root have the required pattern. Every quartet away from the root with at most one of u,v is transitive. With both and two leaves w,z, label the directions u→v, v→w,z, w,z→u and w→z, without changing the determinant. Switching v makes w dominate and the rest transitive, so its determinant is 1. Thus both equality types give exactly the same description in terms of C. Choose a new root outside C; the resulting rooted report is the single marked trio.

## The full profile of the single-trio family

In the new root gauge, the sole directed triangle C is a module. Order the quotient blocks, and order the three triangle vertices consecutively so the whole tournament comes from a total order by reversing just the long edge of that consecutive triple. For an even index set not containing both flipped endpoints, the Pfaffian is 1. If it contains them, their relative position distance inside the index set is 1 or 2. The Pfaffian change from that one edge entry is -2 times its cofactor. This cofactor is +1 at position distance 1 and -1 at distance 2: the deleted minor is transitive, and the standard Pfaffian expansion on the two positions gives their parity sign. Thus the new Pfaffian is -1 if the middle vertex is absent and 3 if present. Squaring removes ordering signs.

All (n-3)! classes in the rooted single-trio fiber therefore give the same entire profile. The equality classification above shows that no other nontrivial profiles can attain the bound. In particular the common characteristic polynomial of S in such a class family is

    sum_{k>=0} [binom(n,2k) + 8 binom(n-3,2k-3)] lambda^(n-2k),

with k<=floor(n/2) and out-of-range binomial coefficients zero. The class ambiguity is not caused by an unobserved relabeling: all index sets are fixed and the block order varies on those labels.

## Replay

Direct Pfaffians on every even index set, for every consecutive flipped-trio placement through n=10:

```js
function pf(S,V){
 if(V.length===0)return 1;
 let out=0;
 for(let j=1;j<V.length;j++)
   out+=(j%2?1:-1)*S[V[0]][V[j]]*pf(S,V.filter((_,i)=>i!==0&&i!==j));
 return out;
}
for(let n=4;n<=10;n++) for(let p=0;p<=n-3;p++){
 const S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
 S[p][p+2]*=-1;S[p+2][p]*=-1;
 for(let mask=0;mask<2**n;mask++){
   const V=Array.from({length:n},(_,i)=>i).filter(i=>(mask>>i)&1);
   if(V.length%2===0) {
     const expected=[p,p+1,p+2].every(i=>V.includes(i))?9:1;
     if(pf(S,V)**2!==expected)throw Error([n,p,mask]);
   }
 }
}
console.log("all even masks for every placement through n=10");
```
