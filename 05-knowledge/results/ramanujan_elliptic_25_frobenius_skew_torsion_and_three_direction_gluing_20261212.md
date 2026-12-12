# The elliptic tournament splits into two Frobenius wings over Q, with eight integral gluing digits

The [25-point j=0 elliptic tournament](ramanujan_elliptic_89_full_five_torsion_25_tournament_20261212.md) has 300 arcs. Let S be its signed adjacency (entries 0,±1) and F the permutation of the 89-Frobenius. Then S splits into S_+=(S+FSF⁻¹)/2 and S_-=(S−FSF⁻¹)/2, the two norm packets kept and reversed. The wings annihilate each other: each is rank 12, they have disjoint rational image spaces, and together span the rational zero-sum space. **The corresponding integral sublattices miss eight independent mod-five digits.** This is a stronger distinction than counting 150 changed arcs.

## Spectrum and Smith audit

Use additive characters of F5². The coefficient pair (c1,c2) for the eigenvalue c1(z−z⁻¹)+c2(z²−z⁻²), z=e^(2πi/5), is one of (−3,−1),(1,−3),(−1,3),(3,1), each appearing six times; the trivial character gives zero. This is the 25-line replay below, including the exact signed character sums. For each nontrivial character exactly one wing gives this eigenvalue, the other gives zero. The minus wing covers precisely the three dual directions (1,0),(0,1),(4,1) in the chosen chart (and all nonzero multiples of each).

Put a=z−z⁻¹,b=z²−z⁻². Then a²+b²=−5, a²−b²=ab=−√5. The two distinct eigenvalue squares have sum −50 and product 125, giving the full characteristic polynomial
```
                     t (t⁴+50t²+125)^6.
```
The pseudo-determinant is 5^18. Since the two nullspaces of the rank-24 signed matrix are both spanned by the all-ones vector, the adjugate is constant up to its sign, and each principal cofactor is 5^18/25=5^16. Thus the product of its 24 finite Smith factors is 5^16 with no other prime present. Elimination over Z/5^8 certifies Smith entries 1 (12 times), 5 (8), 25 (4), and one zero. The signed matrix is not the integer projection that gives the following lattice quotient.

## General three-direction gluing law

For any prime p≥5 let L be the zero-sum lattice on F_p². Nonconstant additive characters are divided among p+1 projective directions. Choose any three directions, take the corresponding rational subspace U, and let W be the rational subspace of all remaining directions. Both lie in L⊗Q and are complementary. Then
```
          L / ((L ∩ U) + (L ∩ W))  ≅  (Z/p)^(3p−7).
```
In particular, at p=5 the exact quotient is (Z/5)^8, not a direct product decomposition over the integers.

For a direction represented by a nonzero linear form ℓ, let D_ℓ take the sums along each level set of ℓ and repeat that sum on its p points. On L, D_ℓ/p is the rational projection onto its character direction: other nontrivial characters sum to zero on the level sets and constants are absent. For the three chosen directions, set D=ΣD_ℓ. The kernel of D mod p on L consists exactly of vectors whose projection D/p lies in L, equivalently the two summands both lie in L. Thus the quotient is elementary abelian and its dimension is the rank of D mod p restricted to the augmentation space.

To calculate that rank, the kernel of D_ℓ in matrix-entry notation is 1−ℓ(x−y)^(p−1) in F_p. Terms constant in y vanish on the augmentation space. Degree r in y and degree p−1−r in x pair via
```
                      Σ_ℓ ℓ(x)^(p−1−r) ℓ(y)^r
```
(up to a common minus sign), because the binomial signs cancel mod p. Homogeneous evaluation spaces in degrees 0 through p−1 are independent as functions on F_p²: all their monomials have each exponent <p. Thus the moment and output degrees can be audited separately. For three distinct directions their powers span dimension 2 in degree 1 and 3 in each degree 2,…,p−1. After a projective change use x,y,x+y; the mixed monomial gives independence. At r=1 the paired rank is 2, at r=p−2 it is 2, and at r=p−1 it is 1 (the sum of the three powers is nonzero). Each r=2,…,p−3 gives rank 3 because both power triples are independent. The result is 2+2+1+3(p−4)=3p−7.

### All partitions of directions

In fact for any odd prime and any k with 1≤k≤p, the gluing quotient for a k | (p+1−k) partition of the projective directions is
```
                  (Z/p)^[ k(p+1−k)−1 ].
```
It is independent of which directions were chosen. To see this, replacing the chosen set by its complement negates D modulo p on the augmentation space: the sum over all directions is pI+J (one direction annihilates each nonzero difference). Work on the smaller side of size h=min(k,p+1−k). For h distinct projective directions the space of their powers of degree j<p has dimension min(h,j+1); use the Vandermonde matrix on distinct slopes, including the infinity column if present. For each term with r and p−1−r, at least one side has degree ≥h−1, hence its h vectors are independent. Pairing the two sides has rank min(h,r+1,p−r), with no possible cancellation from excess columns. Summing over r=1,...,p−1 gives h(p+1−h)−1 as claimed. This proves in particular that the odd-prime gluing defect is always one-digit torsion, even though its rank is largest near the balanced partition.

The torsion here comes from returning to the *same integral chart* after splitting the rational eigenspaces. It is distinct from the [binary Golay two-torsion gluing](ramanujan_binary_golay_89_cell_associativity_six_mark_torsion_20261212.md) and from the two-lift parity obstruction on the full E(F_(89²)) group. No transfer to the unbounded ordinal problem is asserted.

## Replay

```js

const v=x=>[x%5,Math.floor(x/5)], n=(a,b)=>((a%5+5)%5)+5*((b%5+5)%5);
const add=(x,y)=>n(v(x)[0]+v(y)[0],v(x)[1]+v(y)[1]), neg=x=>n(-v(x)[0],-v(x)[1]);
const mul=(x,y)=>{const [a,b]=v(x),[c,d]=v(y);return n(a*c-b*d,a*d+b*c-b*d);};
const pow=(x,j)=>{let y=1;while(j-- >0)y=mul(y,x);return y;};
const eta=Array.from({length:24},(_,i)=>i+1).find(x=>new Set(Array.from({length:24},(_,j)=>pow(x,j))).size===24);
const id=Array.from({length:24},(_,j)=>pow(eta,j)),logs=new Map(id.map((x,j)=>[x,j]));
const bit=(m,k)=>((m>>(k%4))&1)^(k%8>=4?1:0);
const edge=(m,x,y)=>x!==y&&bit(m,logs.get(add(neg(x),y))%8)===1;
function refine(m,marks){
 let c=Array.from({length:25},(_,x)=>marks.includes(x)?1+marks.indexOf(x):0),sizes=[];
 while(true){
  const k=1+Math.max(...c);
  const sig=c.map((a,i)=>{const q=Array(k).fill(0);for(let j=0;j<25;j++)if(edge(m,i,j))q[c[j]]++;return [a,...q].join();});
  const keys=[...new Set(sig)].sort(),next=sig.map(s=>keys.indexOf(s));
  sizes.push(keys.length);if(keys.length===k)return {c:next,sizes};c=next;
 }
}

const wrap=(x)=>((x%5+5)%5);
function rk(B){const A=B.map(a=>a.map(wrap));let r=0;for(let j=0;j<A[0].length;j++){
 const k=A.findIndex((a,i)=>i>=r&&a[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];
 const a=A[r],iv=[0,1,3,2,4][a[j]];
 for(let i=r+1;i<A.length;i++){const z=wrap(A[i][j]*iv);for(let l=j;l<a.length;l++)A[i][l]=wrap(A[i][l]-z*a[l]);}r++;
}return r;}
const dirs=[[1,0],...[0,1,2,3,4].map(k=>[k,1])];
function fftMask(k,mask){const [a,b]=k,c=Array(5).fill(0);for(let x=1;x<25;x++){const [s,t]=v(x);if(mask(x))c[(a*s+b*t)%5]+=edge(15,0,x)?1:-1;}return c;}
const split=dirs.filter(k=>fftMask(k,x=>pow(x,12)===4).some(Boolean));
const I=(i,j,[a,b])=>{const [s,t]=v(i),[z,w]=v(j);return wrap(a*(s-z)+b*(t-w))===0?1:0;};
const D=Array.from({length:25},(_,i)=>Array.from({length:24},(_,k)=>split.reduce((a,q)=>a+I(i,k+1,q)-I(i,0,q),0)));

function local(m,p=5){
 const P=5**8, md=x=>(x%P+P)%P;
 const A=Array.from({length:25},(_,x)=>Array.from({length:25},(_,y)=>x===y?0:edge(m,x,y)?1:P-1));
 const val=x=>{if(!x)return 8;let v=0;while(x%p===0){v++;x/=p;}return v;};
 const inv=x=>{let a=x,b=P,u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1)throw Error("inv");return md(u);};
 const out=[];
 for(let k=0;k<25;k++){
  let a=k,b=k,r=8;
  for(let i=k;i<25;i++)for(let j=k;j<25;j++)if(val(A[i][j])<r){a=i;b=j;r=val(A[i][j]);}
  if(r===8){out.push("zero");break;}
  [A[a],A[k]]=[A[k],A[a]];for(let i=0;i<25;i++)[A[i][b],A[i][k]]=[A[i][k],A[i][b]];
  const u=inv(A[k][k]/5**r);
  for(let i=k+1;i<25;i++){
   const q=md((A[i][k]/5**r)*u);
   for(let j=k;j<25;j++)A[i][j]=md(A[i][j]-q*A[k][j]);
  }
  out.push(r);
 }
 return out;
}

if(JSON.stringify(split)!=="[[1,0],[0,1],[4,1]]"||rk(D)!==8)throw Error("integral gluing");
const H={};
for(let k=0;k<25;k++){
 const pq=v(k),P=fftMask(pq,x=>true),M=fftMask(pq,x=>pow(x,12)===4);
 const key=P.slice(1,3).join(",");H[key]=(H[key]??0)+1;
 if(k!==0&&!(M.every(x=>x===0)||M.join()===P.join()))throw Error("overlap");
}
if(JSON.stringify(H)!=='{"0,0":1,"-3,-1":6,"1,-3":6,"-1,3":6,"3,1":6}')throw Error("spectrum");
if(local(15).join()!==[...Array(12).fill(0),...Array(8).fill(1),...Array(4).fill(2),"zero"].join())throw Error("Smith");

```
