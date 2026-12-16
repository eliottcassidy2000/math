# A rank test for holes on one width-eight wheel

The [minimal multiway wheel obstructions](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md) ask how many branches are needed to lose the last common hole. Here is a separate rank test, with an explicit alias and an exact repair. It concerns arithmetic fingerprints of an admissible offset model, not consecutive-prime realization or Gilbreath's left edge.

Fix an odd prime p>17, filler C=0 mod p, and K a unit mod p. Translate by the common seam and divide by K. Put a weight w(r) on each nonzero residue r; for hole tomography it is zero on addresses already visited by the prefix. A full new block with marked step a reads the sum of w(ja) for j=1,…,8. An alternating new block reads the same sum for j=1,…,4 because the filler steps repeat already visited addresses. Count distinct addresses, not multiplicity. Every nonzero a is a legal *parameter* for the read: the other required residue of the source letter modulo 3 can be chosen by CRT, and its positive representative can be as large as necessary. This is not a statement that all choices pass the whole wheel.

## Exact joint missing directions

Write A=χ(2), B=χ(3), U=χ(5), V=χ(7) for a complex multiplicative character χ. Multiplicative Fourier analysis diagonalizes both readouts. Their two eigenvalues are
```
S4 = 1 + A + B + A²,
S8 = S4 + U + AB + V + A³.
```
A character is invisible to both if and only if either
```
A = B = −1 and U = −V,
or
A = ±i, B = −A and {U,V} = {A,−1}.
```
Indeed four unit complex numbers summing to zero pair antipodally: two unit numbers with a nonzero given sum are unique as an unordered pair (the chord midpoint argument); the zero-sum case already has one antipodal pair. In S4, pair 1 with A, A², or B to get precisely the stated possibilities for A and B. Substituting in S8 gives U+V=0 in the first case and U+V=A−1 in the second; the same chord argument settles U,V. No choice of labels or ordering of the branches enters this criterion.

Thus a vector invisible to both types of reads is invariant under r↦16r. It is enough to fix one known address in each orbit of multiplication by 16. If 2 is primitive mod p, there are gcd(4,p−1) such orbits. In the ordinary alternating–full prefix with source letters 1 and 5, the *full* block already visits normalized relative addresses −5,−10,−20,−40 before the seam. These meet all the orbits. **Consequently the marked counts uniquely reconstruct any weight on the holes of this prefix whenever 2 is primitive mod p**, even when the two unconstrained read banks together are singular. For general p, restrict the blind characters to the marked addresses, or equivalently solve the remaining linear equations on the much smaller quotient by ⟨16⟩.

At p=53, 2 generates the group. The 2-discrete logs of 3,5,7 are 17,47,14. The quadratic character is invisible; the two order-four candidates do not pass the condition on B, and there are no other candidates. Thus the rank of both unmarked read banks together is exactly 51 rather than 52. Keeping even a single already visited residue kills the remaining alias. The modular row-reduction replay checks ranks 51 and 52 independently.

## What a minimal obstruction certifies

If a set of branches minimally fills the available holes, every branch has a private hit not supplied by any other branch. Keep one private address per branch and the coverage matrix restricted to those rows is an identity matrix. Thus that particular family of columns is independent, even though the full read bank need not be. Independence by itself does not imply coverage or minimality: private rows are the certificate, and the Boolean union still needs its own check. This separates a marked rank test from the wheel's actual gluing verdict.

```js
function rank(A,P=1009){
 const mod=x=>(x%P+P)%P;
 const inv=x=>{let y=1;for(let i=0;i<P-2;i++)y=y*x%P;return y;};
 A=A.map(row=>row.slice());let j=0;
 for(let k=0;k<A[0].length;k++){
  let p=j;while(p<A.length&&!A[p][k])p++;
  if(p===A.length)continue;
  [A[j],A[p]]=[A[p],A[j]];
  const v=inv(A[j][k]);
  for(let h=0;h<A[0].length;h++)A[j][h]=mod(A[j][h]*v);
  for(let i=j+1;i<A.length;i++)if(A[i][k]){
   const u=A[i][k];for(let h=k;h<A[0].length;h++)A[i][h]=mod(A[i][h]-u*A[j][h]);
  }
  j++;
 }
 return j;
}
function data(p){
 const all=[...Array(p-1)].map((_,i)=>i+1);
 const M=[4,8].flatMap(k=>all.map(a=>{
  const S=new Set([...Array(k)].map((_,i)=>a*(i+1)%p));return all.map(r=>Number(S.has(r)));
 }));
 const J=[1,2,4,8].map(a=>((p-5*a%p)%p));
 return [rank(M),rank([...M,...J.map(x=>all.map(r=>Number(r===x)))])];
}
if(String(data(53))!=="51,52")throw Error("53 census");
console.log("53 replay passed");
```
