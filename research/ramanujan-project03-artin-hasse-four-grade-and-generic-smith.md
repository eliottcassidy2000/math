# Four-grade Artin–Hasse blocks and the first asymmetric local profile

The [three-grade Artin–Hasse computation](https://github.com/eliottcassidy2000/math/blob/c63411482b421c86199b281ace4c3fd8e7c6056c/research/project03-artin-hasse-residue-block-relative-smith.md) is symmetric on each block. The first four-grade block breaks this symmetry, at N=3p−2 for **every odd p**. More generally the residue classes away from the first few grades have an exact arithmetic progression of Smith exponents below degree p².

Use the same marked Artin–Hasse coordinate, so the wild grade j is the power of L(z)=z+z^p/p+… while the tame grade j is z^j. In a residue block starting at j∈{1,…,p−1} of length l with last grade <p², rows and columns i,c=0,…,l−1 have lower-triangular entries

    A[i,c] = p^(c−i) binom(j+c(p−1), i−c)      (i≥c).

The results below count p-digits; over a ramified DVR multiply by v_R(p).

## Generic blocks: j≥l−1

The relative exponents are 1−l,3−l,…,l−1. To see this, multiplying a k-minor by its row/column powers leaves an integral minor of the binomial matrix. The largest possible denominator exponent is k(l−k), attained in weight by the bottom k rows and first k columns. That minor is a unit after scaling. Indeed let R=l−k. Mod p its entries are binom(j−c,R+i−c), for i,c=0,…,k−1, with negative lower indices interpreted as zero. By j≥l−1, factor (j−c)! from column c and 1/[(j−R−i)!(R+i)!] from row i. All factorials are units because their arguments are between zero and p−1. The remaining entries are the falling factorials (R+i)_(c), whose monic degrees c=0,…,k−1 give a Vandermonde on k distinct residues. Thus the sum of the smallest k exponents is exactly −k(l−k). Differences give the stated profile.

## Exceptional four-grade blocks

For j=1 the profile is (−1,−1,0,2). For j=2 it is (−2,−1,1,2). Every j≥3 is generic and gives (−3,−1,1,3).

Here are the corner calculations covering the two exceptions. The minimum entry valuations in the original matrix are −1 and −2 respectively, directly from the displayed formula. For k=2 the only minor with potential weight four is bottom two rows, first two columns. Its scaled determinant is

    j(j−1)(j+p−1)(j+3p−2)/12.

At j=2 its valuation is exactly one, including at p=3, so the minimum two-minor valuation is −3. At j=1 it vanishes, as do the weight-three candidates except the minor of rows 1,3 and columns 0,1 (indices zero-based). That minor has valuation −2: the first column has zero entries in rows 2 and 3, and its row 1 times the (3,1) entry is p^(−3) binom(p,2). So the minimum two-minor valuation is −2.

For the largest exponent, use the minimum entry valuation in the inverse matrix. In the inverse coefficient of the maximum displacement three, Lagrange inversion (or the four-row triangular inverse) gives

    −j(j+3p−2)(j+3p−1)/(6p³).

This has valuation −2 at j=1 and j=2, also for p=3 (the factor 3p then supplies two digits and the 6 costs one). Lesser displacements cannot have entry valuation below −2: the inverse recursion adds products whose total displacement is at most two. Therefore the largest exponent is 2 in each exception. The determinant is 1, so the remaining exponent follows.

At N=3p−2 only j=1 first acquires its fourth grade; all other blocks are still symmetric by the three-grade result. This is therefore the first asymmetric multiset for the entire marked relative comparison, **even though the maximum denominators in the two directions are still equal at that cutoff**. Equality of the maxima is much weaker than equality of the elementary divisor profiles. Neither test compares distinct primes.

Archive parallel: the [split-branch consecutive-minor theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/16d993c72526218748ad9afc370979c5c8a57670/sources/project03-single-wild-jet-complete-smith-via-weighted-p-ordering.md) also creates a Vandermonde, but for the unnormalized split branch. Here the unit minor is a weighted corner in the normalized marked comparison.

## Replay

The code independently eliminates 542 generic and 14 exceptional blocks modulo powers of p, over the first seven odd primes.

```js
function C(n,r){if(r>n)return 0n;let z=1n;for(let i=1;i<=r;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
function inverse(x,m){let a=x,b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error('unit');return (u%m+m)%m}
function profile(p,j,l){
 const P=BigInt(p),S=l-1,M=P**BigInt(3*l+2),A=Array.from({length:l},(_,i)=>Array.from({length:l},(_,k)=>i<k?0n:C(j+k*(p-1),i-k)*P**BigInt(S-i+k)%M));
 const vp=x=>{if(!x)return 3*l+2;let n=0;while(x%P===0n){x/=P;n++}return n};
 let e=[];
 for(let k=0;k<l;k++){
  let x=k,y=k;for(let i=k;i<l;i++)for(let j=k;j<l;j++)if(vp(A[i][j])<vp(A[x][y]))[x,y]=[i,j];
  [A[x],A[k]]=[A[k],A[x]];for(const r of A)[r[y],r[k]]=[r[k],r[y]];
  let v=vp(A[k][k]),d=P**BigInt(v),u=inverse(A[k][k]/d,M/d);e.push(v-S);
  for(let i=k+1;i<l;i++){let b=A[i][k]/d*u%(M/d);for(let j=k+1;j<l;j++)A[i][j]=((A[i][j]-b*A[k][j])%M+M)%M}
 }
 return e.join(',');
}
let generic=0,exceptions=0;
for(const p of [3,5,7,11,13,17,19]){
 for(let l=1;l<=p;l++)for(let j=Math.max(1,l-1);j<p;j++){
  if(j+(l-1)*(p-1)>=p*p)continue;
  if(profile(p,j,l)!==Array.from({length:l},(_,k)=>2*k-l+1).join(','))throw Error([p,j,l]);
  generic++;
 }
 for(let j=1;j<=2;j++){
  if(profile(p,j,4)!==(j===1?'-1,-1,0,2':'-2,-1,1,2'))throw Error([p,j]);
  exceptions++;
 }
}
console.log({generic,exceptions});
```
