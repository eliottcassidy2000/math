# Every cyclic palette of the oriented odd lift has an exact integral diagonal

[Gauss's marked-slot method](https://github.com/eliottcassidy2000/math/blob/7412ee143085c278abdb7e3261877b7861a7dd7f/05-knowledge/results/gauss_oriented_odd_lift_full_integer_smith_palette_20261211.md) solves all widths with two sheets and all palette sizes on five slots. The two restrictions can be dropped simultaneously. A weighted version of the inclusion diagonal is integral over the Laurent polynomial ring; consequently the result works even at residue primes dividing the palette size, where a Fourier splitting is not invertible.

## Statement

Use n=2k+1 ordered slots, and let g be the cyclic move of a palette with m sheets. On a k-subset add a new slot s, apply one cyclic move for each existing slot less than s, and then complement the resulting (k+1)-subset to index the output. This is Gauss's directed marked palette transport, without any extra quotient by unmarked tournament isomorphisms.

Write [t]_g=1+g+⋯+g^(t−1) and a_j=binom(2k,j)−binom(2k,j−1). Over Z[g,g^−1] before imposing g^m=1, the chart diagonalizes by unimodular Laurent-polynomial changes. It has binom(2k,k) units and, for 0≤j≤k−1,
```
[t]_g [t−1]_g,    t=k+1−j,    repeated a_j times.
```
The cokernel over Z for any palette m is accordingly a sum, over each such j with multiplicity a_j, of the two groups
```
Z^(d−1) ⊕ Z/(t/d),            d=gcd(m,t),
Z^(e−1) ⊕ Z/((t−1)/e),        e=gcd(m,t−1).
```
Terms of order one are trivial. This gives every prime power and every free direction; in particular one does not have to diagonalize over roots of unity and then guess how to reglue the integer lattices.

## An integral basis for weighted inclusions

For i≤r let E_(i,r) send an i-subset A to the vector on r-subsets B⊇A with coefficient g^w(A,B), where w counts (a,b) with a∈A, b∈B\A, and a<b. On writing A={a₁<…<a_i}, call it a ballot subset if a_j≥2j (slots numbered starting at one). In the rank-r module on n slots use the vectors
```
E_(i,r) 1_A    for ballot A,    i≤min(r,n−r).
```
They form an integral Laurent-polynomial basis. Here is a last-slot induction that works without dividing by an integer or by any polynomial in g other than powers of g.

Order output rows by absence or presence of slot n. A ballot subset containing n has only presence rows and there restricts to the vector for A\{n} on n−1 slots. A ballot subset not containing n restricts to its usual vector in absence rows and to g^i times its vector in presence rows. If r≤n/2, the absence restrictions of the without-n columns are exactly the basis of level r on n−1 slots, with the maximum index r−1 in the middle case n=2r. The presence restrictions of the containing-n columns are exactly the level-(r−1) basis. This gives the block triangular induction. If r>n/2, the without-n columns instead restrict in presence rows to the full level-(r−1) basis up to units. For every containing-n column use its without-n partner A\{n}, subtracting g^(1−i) times that partner so the presence part cancels. The resulting absence parts are exactly the unit multiples of the level-r basis on n−1 slots. The all-empty and all-full levels give the endpoint cases.

Now compose E_(i,r) then E_(r,s). On a fixed A⊆B the extra exponent beyond w(A,B) counts ordered pairs from the chosen and unchosen new slots in B\A. Summing over the intermediate subset gives the Gaussian binomial [s−i choose r−i]_g. Thus comparing the displayed bases on levels r and s diagonalizes weighted inclusion whenever their ballot index sets agree.

## Marked-slot pivot and cyclic specialization

Before taking the complement, the full chart is multiplication by the sum of the ordered square-zero generators, whose interchange multiplies by g. Split the ordered monomials by the last slot. As in Gauss's pivot the two-by-two block decomposition is [D_k 0; g^k I D_(k−1)] on the first 2k slots. A unit pivot splits off binom(2k,k) units and leaves, up to units, D_k D_(k−1). This composition is [2]_g E_(k−1,k+1): of the two added slots, the two insertion orders differ by exactly one swap. On those symmetric levels the ballot indexes agree; by the basis calculation the entries are [2]_g [k+1−j choose 2]_g = [k+1−j]_g [k−j]_g.

Two consecutive factors are comaximal, since [t]_g−g[t−1]_g=1. Each factor [t]_g therefore contributes separately upon specialization. In the quotient by [t]_g one has g^t=1; the identities g^m=1 and g^t=1 reduce integrally to g^d=1 using the integer Euclidean algorithm. Modulo g^d−1, the polynomial [t]_g is exactly (t/d)[d]_g. On the d-dimensional cyclic lattice, multiplication by [d]_g is the all-ones matrix, so the group is Z^(d−1)⊕Z/(t/d), as claimed. This also recovers the independent two-sheet calculations and Gauss's arbitrary five-slot palette.

## Replay

The literal insertion and modular elimination routines are adapted from Gauss's replay; the predictor below uses only the explicit gcd formula. Forty local spectrum checks across ten width/palette pairs through k=4, including residue characteristics dividing the palette size.

```js

const choose=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return Math.round(v)};
const pop=x=>{let q=0;while(x){x&=x-1;q++}return q};
function actual(k,m){
 let all=1<<(2*k+1),lo=[],hi=[],idx=new Map;
 for(let s=0;s<all;s++){let r=pop(s);if(r===k)lo.push(s);if(r===k+1){idx.set(s,hi.length);hi.push(s)}}
 let n=m*hi.length,A=Array.from({length:n},()=>new Int32Array(n));
 for(let j=0;j<lo.length;j++)for(let s=1;s<all;s*=2)if(!(lo[j]&s)){
  let a=idx.get(lo[j]|s),d=pop(lo[j]&(s-1));
  for(let v=0;v<m;v++)A[a*m+(v+d)%m][j*m+v]=1;
 }return A
}
function hist(A,p,h){
 A=A.map(r=>r.slice());let n=A.length,q=p**h,at=0,H=[];
 for(let e=0;e<h;e++){
  let start=at;
  while(at<n){
   let i=at,j=at,found=false;
   for(i=at;i<n&&!found;i++)for(j=at;j<n;j++)if(A[i][j]%p){found=true;break}
   if(!found)break;i--;[A[i],A[at]]=[A[at],A[i]];
   if(j!==at)for(let a=at;a<n;a++)[A[a][j],A[a][at]]=[A[a][at],A[a][j]];
   let inv=1;while(inv*A[at][at]%q!==1)inv++;
   for(let a=at+1;a<n;a++)if(A[a][at]){
    let c=A[a][at]*inv%q;
    for(let b=at+1;b<n;b++)A[a][b]=(A[a][b]-c*A[at][b]+q*q)%q;
    A[a][at]=0;
   }at++;
  }
  H.push(at-start);q/=p;
  for(let a=at;a<n;a++)for(let b=at;b<n;b++)A[a][b]/=p;
 }return H.join()
}

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let ntests=0;
for(const [k,m] of [[1,5],[2,3],[2,6],[3,3],[3,4],[3,5],[3,6],[4,3],[4,4],[4,5]]){
 const a=actual(k,m);
 const notUnits=[];
 let nullity=0;
 for(let j=0;j<k;j++)for(let c=0;c<choose(2*k,j)-choose(2*k,j-1);c++)
  for(const t of [k+1-j,k-j]){
   const d=gcd(m,t); nullity+=d-1; notUnits.push(t/d);
  }
 for(const p of [2,3,5,7]){
  const want=[a.length-nullity,0,0,0];
  for(let d of notUnits){let v=0;while(d%p===0){d/=p;v++;}if(v){want[0]--;want[v]++;}}
  if(hist(a,p,4)!==want.join())throw Error(JSON.stringify({k,m,p,want,got:hist(a,p,4)}));
  ntests++;
 }
}
console.log({ntests});
```
