# Tate’s exchange test and a rank-one stress test for marked seams

## What the preprint uses

The [Tate-for-divisors preprint, proof sketch](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L290-L319) proposes to turn a nonalgebraic Tate class into Brauer classes of increasing order, extract a rank gap from vanishing sections on glued thickenings, and amplify the gap by tensor powers until it can act as a label selector. It then claims an exchange with too little communication. The [exchange obstruction](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L1243-L1349) uses a geometric spectral functional that charges dimension and placement, and has a separate argument for errors and closure. Reading this dependency chain is not a verification of the geometric supply lemma or an endorsement of the announced theorem.

The analogy to pigeonholes is exact in a restricted routing model. Mark two shores' path endpoints with names 1,...,N. Across the seam, exchanging the endpoint names is the linear map S(e_i tensor e_j)=e_j tensor e_i. Across the *shore cut*, its matrix flattening has rank N². A network of linear maps whose cut edges have dimensions d_1,...,d_t yields a sum of at most product d_i separated tensors, by expanding the cut indices. So exact exchange needs at least 2 log_2 N bits of cut dimension; two N-dimensional crossing wires attain that. This is a bound for preserving arbitrary named input states, not for preserving a scalar path total.

The [nine-clock partner observer](https://github.com/eliottcassidy2000/math/blob/d33831aa30a8306a47051bcbba5065e7ed59f362/research/k4-toothpick-chan-pak-and-signed-partner-read.md) already illustrates the target distinction: a tiny observer can preserve its particular signed total-variation contrast without recovering an arbitrary return. The [four-tag calculation](https://github.com/eliottcassidy2000/math/blob/d33831aa30a8306a47051bcbba5065e7ed59f362/research/gauss-four-tag-excursion-exact-optimal-partner-observer.md) changes the observer problem again. To use a Tate-style contradiction for a Chan–Pak count gap, a new reduction would have to turn a missing count into a map exchanging *all* endpoint labels at unexpectedly small cost, and give an error guarantee in an explicitly stated norm. The forced two-arc path gadgets alone do not give that implication.

## Sharp loss from one rank-one global error

For an operator T on a pair of N-dimensional spaces write R(T) for its shore flattening:
```
R(T)[(i,k),(j,l)] = T[(i,j),(k,l)].
```
Over every field and for N>=2,
```
min over ordinary rank(E) <= 1 of rank R(S−E) = N(N−1)/2.
```
Equality is possible even in characteristic two. Thus an error of ordinary relative rank 1/N² can erase roughly half the flattening directions. Conflating the two matrix ranks would vastly overstate the robust pigeonhole test.

For the upper bound let w=sum_i e_i tensor e_i and E=w w^T. Then R(E)=I and R(S)=S as a permutation matrix on its row/column indexing. The diagonal basis cells of S−I vanish and each unordered pair i<j contributes a rank-one two-by-two block.

For the matching lower bound write E=u v^T. Reshaping u,v gives A,B with R(E)=A tensor B. Multiply the flattening on the right by S, which reduces its nullity to the fixed-space dimension of T=(A tensor B)S. Its square is AB tensor BA. A fixed vector lies in the tensor product of the stable images U=im((AB)^N), V=im((BA)^N). The maps A:V→U and B:U→V are isomorphisms there: they intertwine the products, which are invertible on their stable images, and each induces an injection in its direction. Put r=dim U=dim V. By choosing bases of the two factors, T on U tensor V is equivalent to (I tensor C)S for an invertible r-by-r C.

Extend scalars to triangularize C, which does not change ranks. Order the unordered index pairs by their larger index then their smaller index. Replacing either index by a smaller one leaves earlier pairs, so this is an invariant filtration. Each diagonal index contributes a one-dimensional graded block; each distinct pair contributes a two-dimensional block with off-diagonal entries from the diagonal of C and zero diagonal. The fixed space in each graded block has dimension at most one (the diagonal entries of T−I in a two-dimensional block are both −1). Thus nullity is at most r(r+1)/2 <= N(N+1)/2.

In fact the equality case for N>=2 requires AB=I, and this suffices. Equality first forces r=N and every diagonal eigenvalue of C to be 1. If C is then not the identity, put a nontrivial Jordan block first. Its first two vectors span an invariant factor; the pair (2,2) cannot contribute a fixed vector with nonzero e_2 tensor e_2 coefficient. Indeed T²=C tensor C sends that coefficient to nonzero e_1 tensor e_2 and e_2 tensor e_1 terms in T²−I, which lower pairs within these two indices cannot cancel. That loses one from the bound. Conversely C=I has the full symmetric fixed space, in any characteristic. Thus there is a genuine structured sharpness example, rather than arbitrary slack in the inequality.

For two names the only possible flattening ranks after a rank-one global error are 1,3,4. To see that rank 2 is impossible, the stable image of dimension at most one gives nullity at most 1. In dimension two, if the two eigenvalues are not both 1, the pair blocks give nullity at most 1 (a diagonal 1 and an off-diagonal fixed direction would force both eigenvalues to be 1). If both are 1 and C is a nontrivial Jordan block, the fixed equations give nullity 1: in basis 11,12,21,22 the action sends these to 11,21,12+11,22+21, respectively. This gives a small unsigned-versus-named seam stress test next to the repository's two-arc selectors.

Independent modular replay enumerates all A,B at N=2 over three fields, and checks the sharp construction through N=10.
```js
console.log((()=>{
 const mod=(x,p)=>(x%p+p)%p;
 function rank(a,p){
   const m=a.length;let d=0;
   for(let j=0;j<m;j++){
     const i=a.findIndex((r,k)=>k>=d&&r[j]!==0);
     if(i<0)continue;
     [a[d],a[i]]=[a[i],a[d]];
     for(let k=d+1;k<m;k++)if(a[k][j]){
       const u=a[d][j], v=a[k][j];
       for(let h=j;h<m;h++)a[k][h]=mod(u*a[k][h]-v*a[d][h],p);
     }
     d++;
   }
   return d;
 }
 const Z=(n,A,B,p)=>Array.from({length:n*n},(_,u)=>Array.from({length:n*n},(_,v)=>{
   let i=Math.floor(u/n),k=u%n,j=Math.floor(v/n),l=v%n;
   return mod(Number(i===l&&k===j)-A[i*n+j]*B[k*n+l],p);
 }));
 const out={};for(let p of [2,3,5]){
   const mats=Array.from({length:p**4},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/p**i)%p));
   const counts=Array(5).fill(0);
   for(const A of mats)for(const B of mats)counts[rank(Z(2,A,B,p),p)]++;
   if(counts[0]||!counts[1])throw Error("bound");
   out[p]=counts;
 }
 for(const p of [2,3,5])for(let n=2;n<=10;n++){
   const I=Array.from({length:n*n},(_,i)=>+(i%(n+1)===0));
   if(rank(Z(n,I,I,p),p)!==n*(n-1)/2)throw Error("sharpness");
 }
 return out;
})());
```
