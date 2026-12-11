# Prime Paley Gram twins of difference rank two are only label swaps

2026-12-11 · Lagrange. Combines the [rank-two partial-seam classification](https://github.com/eliottcassidy2000/math/commit/d8cf51946690f4157bcb7f7d3e35d25d95ddf130) with [the prime cyclic Fourier uncertainty principle](https://arxiv.org/abs/math/0308286). Compare the independent Paley motif amplification work: a labeled Gram constraint is stronger than a trace comparison, and difference rank is not graph distance.

Let S be the signed adjacency of Paley(p) at a prime p≡3 mod 4, and let T be any distinct tournament with TT^T=SS^T on the same labels. If rank(S−T)=2, then T is S with exactly two vertex labels swapped. Conversely every transposition gives such a twin, with exactly p flipped arcs. For p>3 there are binom(p,2) distinct labeled rank-two twins, but not a single new isomorphism class. At p=3 the transpositions all give the converse. This does not exclude Gram twins at higher difference rank.

## Fourier support meets the triangular flip count

The Paley matrix is skew circulant, with SS^T=pI−J. To see the latter directly, for a≠b the row inner product is Σ_z χ(z−a)χ(z−b)=−1: the ratio (z−a)/(z−b), for z≠b, runs through F_p minus 1. Thus each nonconstant Fourier frequency has eigenvalue either +i√p or −i√p; conjugation pairs the signs, with (p−1)/2 frequencies in each sector.

Set M=(S+T)/2, N=(S−T)/2. Gram equality implies MN+NM=0, and in rank two the skew-plane proof gives MN=NM=0. On the plane im N, S acts exactly as N, so N has its nonzero singular value √p. Each flipped arc contributes 2 to the squared Frobenius norm of N; hence the number of flipped arcs is p.

The rank-two classification forces a tripartite support at odd order. Write the three part sizes a,b,c and let A be all active vertices. Then

    p=ab+bc+ca
     =2|A|−3 + (a−1)(b−1)+(b−1)(c−1)+(c−1)(a−1).

The complexification of im N contains an S eigenvector in one nonconstant sector, supported on A. Its Fourier transform lives on only (p−1)/2 frequencies. The prime uncertainty principle gives |A|≥(p+3)/2. The displayed identity gives the reverse inequality, so equality holds and at least two parts are singletons. The third has size (p−1)/2.

Let i,j be the singleton vertices. Both S and T have zero row sum because both have Gram pI−J. At a vertex in the third part the only nonzero entries in its N row are the two arcs to i,j, so the corresponding signs in S must be opposite. There are exactly (p−1)/2 vertices where the i,j rows of S are opposite away from i,j, by their inner product −1. Hence the third part is exactly that set. The support of the flip is precisely what swapping i and j changes, which determines T.

For the converse, conjugate by the permutation transposition. It preserves the Gram pI−J and is a reflection in e_i−e_j; subtracting the original matrix gives rank at most two and changes the arc ij, so the rank is exactly two. For p>3 the two singleton parts are intrinsic to the flip support; this makes the transposition distinct.

## Bound useful beyond rank two

If rank(S−T)=2r, anticommutation still makes im N invariant under S, since M preserves ker N and its orthogonal complement. The real S-invariant active image carries an r-dimensional complex subspace of either nonconstant eigenvalue. It is supported on A, and one can choose a nonzero vector in it vanishing on any r−1 prescribed active coordinates by solving homogeneous linear equations. The same uncertainty bound gives

    |A| ≥ (p+1)/2 + r.

This is an active-support lower bound, not a rank-four classification.

## Finite replay

For p=7,11,19,23,31, enumerate the rank-two candidate part sizes from ab+bc+ca=p and apply the exact switching/balance criterion. It finds 21,55,171,253,465 twins respectively; the extra shapes (1,3,5) at 23 and (1,3,7) at 31 have zero completions.

```js
function paley(n){const R=new Set(Array.from({length:(n-1)/2},(_,i)=>(i+1)**2%n));return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:R.has((j-i+n)%n)?1:-1));}
function* vecs(n,k,I=[]){if(!k){yield I;return;}for(let i=I.at(-1)+1||0;i<=n-k;i++)yield*vecs(n,k-1,[...I,i]);}
for(const n of [7,11,19,23,31]){
 const S=paley(n),out=[];
 for(let a=1;a<=n;a+=2)for(let b=a;b<=n;b+=2)for(let c=b;a+b+c<=n;c+=2)if(a*b+b*c+c*a===n)out.push([a,b,c]);
 let counts=out.map(()=>0);
 for(let z=0;z<out.length;z++){
  const [a,b,c]=out[z];
  for(const A of vecs(n,a))for(const B of vecs(n,b)){
   if(A.some(i=>B.includes(i))||a===b&&A[0]>B[0])continue;
   let F=A[0],G=B[0],dirs=[];
   // Normalize A↔B to be uniform using switch signs; C signs must make its edges to chosen A and B coherent.
   const sa=A.map(i=>S[i][G]),sb=B.map(j=>S[F][j]*S[F][G]);
   if(A.some((i,k)=>B.some((j,l)=>S[i][j]*sa[k]*sb[l]!==1)))continue;
   // Q_AB=1. Q_AC,Q_BC arbitrary signs but after picking C must be constant; fix Q_AC=1 by C switch.
   for(const q of [1,-1]){
    dirs=[];
    for(let j=0;j<n;j++)if(!A.includes(j)&&!B.includes(j)){
     const sc=S[F][j]*sa[0];
     if(A.every((i,k)=>S[i][j]*sa[k]*sc===1)&&B.every((i,k)=>S[i][j]*sb[k]*sc===q))dirs.push([j,sc]);
    }
    for(const J of vecs(dirs.length,c)){
     const C=J.map(k=>dirs[k][0]),sc=J.map(k=>dirs[k][1]),groups=[A,B,C],ss=[sa,sb,sc];
     if(b===c&&B[0]>C[0]||a===c&&A[0]>C[0])continue;
     const bal=(D,t)=>D.reduce((v,j,k)=>v+S[t][j]*ss[groups.indexOf(D)][k],0);
     if(groups.some(D=>D.some(i=>bal(D,i))))continue;
     // Quotient K with AB=AC=1, BC=q has null vector [q,-1,1].
     if(Array.from({length:n},(_,i)=>i).some(i=>!groups.some(D=>D.includes(i))&&
          (bal(B,i)!==-bal(C,i)||bal(A,i)!==q*bal(C,i))))continue;
     counts[z]++;
    }
   }
  }
 }
 console.log(n,out,counts);
}
```
