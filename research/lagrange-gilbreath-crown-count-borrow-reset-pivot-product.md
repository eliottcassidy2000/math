# Borrow-reset cuts in the crown count tensor preserve the whole rank profile

The [integral seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3c1c863311c74ba70a8f78046f13bd25c7238b77/concepts/marked-path-jet-comparison/gilbreath-seam-tensor-integral-rank.md) factors a path family at a common state, gap index and physical span. Here an analogous cut is exact in the base-p digits, but we have to retain the *positions* of independent directions to descend to truncated Ferrers blocks. Multiplying unmarked full ranks is not enough.

Use [Weil's two-state borrow transfer](https://github.com/eliottcassidy2000/math/blob/53e2f5abdd8b33bc4db5c42853fc7a2b95961ce4/research/weil-gilbreath-crown-count-rank-entire-two-digit-band.md) for the count matrix at p dividing m, with t<K and C=K−1−t. Work in the no-carry digit algebra with each variable X_i truncated by X_i^p=0. Let d be the digit length of t, using digits indexed from 0.

**Reset test.** If t_i+C_i>=p, cut just after digit i: the transfer factors exactly across this cut. Indeed nonzero transition weights require u_i<=p−1−C_i. A borrow out would force u_i=t_i−j_i−beta+p>=t_i for any incoming beta in {0,1}; the reset inequality makes the cap strictly less than t_i. Thus the shared state is forced to zero, even from a borrowed input. In fact any cut on which every nonzero accepting path has the same state gives a factorization by the same path sum argument. Here transfer weights are coefficient by coefficient and each exponent determines at most one path, so there is no cancellation between paths at a fixed exponent.

For segments starting at digits ell_j, let P_j be the segment polynomial on the reset-to-reset path and E_j be the positions of leading nonzero coefficients of a basis of its full multiplication image in row-echelon form, measured by increasing local digit index. Then the rank on the cut-off algebra a<=N is exactly
```
#{ (e_j) in product E_j : sum_j p^ell_j e_j <= N }.
```
Indeed the full multiplication map for the product has image the tensor product of the segment images. The tensor basis has distinct earliest nonzero indices equal to the sums displayed. Truncating at N kills exactly the basis vectors whose first nonzero index exceeds N; all surviving ones remain independent by their distinct first indices. The truncated multiplication image equals that projection of the full image: the excluded monomials span an ideal, since multiplication either increases the numerical digit index or vanishes. This is why it is safe to truncate only at the very end once the pivot positions are known.

For each shear degree n, the higher digits beyond d are inert, so evaluate the rank formula on low-digit blocks l=0,p^d,2p^d,...<=n with N=min(n−l,p^d−1), then sum with the multiplicities binomial(K−n+m−3,m−3). The rule replaces elimination at a long digit block by short segment eliminations and a digit count. In the extreme case of single-digit segments, each E_j is an interval from the least exponent of the segment polynomial to p−1, because a nonzero univariate factor is a monomial times a unit. A zero segment has empty pivot set and gives rank zero.

**Three-digit example.** At p=m=3, K=23, t=16, we have t=(121)_3 and C=(020)_3. The middle digit is a reset. The low pivot set is {5,7,8} and the high one {0,1,2}, so the global pivots are 5,7,8,14,16,17,23,25,26. For example, the untruncated three-digit block has rank 9 but below cut 18 only six pivots are visible. Summing the cut-off ranks gives 78 for the inventory count matrix. This is a finite count result, not a prime-adjacency or Gilbreath bound.

## Direct replay

Here the unsegmented multiplier is constructed and eliminated directly for 2,594 three-digit inputs over p=2,3,5 and compared with the segment pivot product.

```js
function digits(n,p,d){return Array.from({length:d},()=>{const r=n%p;n=(n-r)/p;return r;});}
function choose(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;}
function coeff(C,t,j,p,d,entry=0,exit=0){
 let b=entry,z=1;let A=digits(C,p,d),T=digits(t,p,d),J=digits(j,p,d);
 for(let i=0;i<d;i++){
  let u=T[i]-J[i]-b;b=+(u<0);u+=p*b;
  if(A[i]+u>=p)return 0;
  z=z*choose(A[i]+u,u)%p;
  for(let k=2;k<=J[i];k++){let w=1;while(w*k%p!==1)w++;z=z*w%p;}
 }return b===exit?z:0;
}
function rankProfile(W,p,d){
 let L=W.length,A=[],E=Array.from({length:L},(_,i)=>digits(i,p,d));
 for(let r=0;r<L;r++)A.push(Array.from({length:L},(_,c)=>r>=c&&E[c].every((v,i)=>v<=E[r][i])?W[r-c]:0));
 let n=0,piv=[];
 for(let r=0;r<L;r++){
  let j=n;while(j<L&&!A[r][j])j++;if(j===L)continue;
  if(j!==n)for(let row of A)[row[n],row[j]]=[row[j],row[n]];
  let u=1;while(u*A[r][n]%p!==1)u++;
  for(let i=r+1;i<L;i++){let q=A[i][n]*u%p;if(q)for(let k=n;k<L;k++)A[i][k]=(A[i][k]-q*A[r][k]+p*p)%p;}
  n++;piv.push(r);
 }
 return piv;
}
let checks=0,examples=[];
for(let p of [2,3,5])for(let t=p*p;t<Math.min(p**3,4*p*p);t++)
 for(let C=0;C<2*p*p;C++){
  const d=3,K=t+C+1;
  const Tc=digits(t,p,d),Cc=digits(C,p,d);
  const cuts=[0,...[0,1].filter(i=>Tc[i]+Cc[i]>=p).map(i=>i+1),d];
  if(cuts.length<3)continue;
  const W=Array.from({length:p**d},(_,j)=>coeff(C,t,j,p,d));
  let got=[0];
  for(let i=1;i<cuts.length;i++){
   const l=cuts[i-1],u=cuts[i],base=p**l,L=p**(u-l);
   const z=Array.from({length:L},(_,j)=>coeff(Math.floor(C/base)%L,Math.floor(t/base)%L,j,p,u-l));
   got=got.flatMap(v=>rankProfile(z,p,u-l).map(g=>v+base*g));
  }
  const expected=rankProfile(W,p,d);
  if(got.sort((a,b)=>a-b).join()!==expected.join())throw Error([p,t,C,got,expected]);
  if(p===3&&t===16&&C===6)examples=[cuts,expected,Array.from({length:K+1},(_,n)=>Math.floor(n/(p**d))*expected.length+expected.filter(x=>x<=n%(p**d)).length).reduce((a,b)=>a+b,0)];
  checks++;
 }
console.log(checks,examples);
```
