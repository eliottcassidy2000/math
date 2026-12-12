# Fourth powers of simple graph adjacencies: exact counts and an eight-phase limit

Let A be the adjacency of a uniform labeled simple graph on n vertices, reduced mod two. The event that its square is square-zero is A^4=0. It has probability **Theta(2^(-n^2/8))**, with a positive limit after rescaling in each residue class mod 8. This weights a target by the size of its graph-root fiber, unlike the [uniform target census](https://github.com/eliottcassidy2000/math/commit/fd1be83d315808db6c7d0a8dc6fc274e4cf3fc28).

There is also a finite marked transfer. Let R_n count graphs with A^4=0 and Z_n count the same graphs with diag(A^2)=0. Then
```
R_(2m+1) - Z_(2m+1) = (2^(2m)-1) Z_(2m),   m>=1.
```
This relates the nonzero-diagonal sector on one order to the zero-diagonal sector on the adjacent order, at the level of the roots themselves.

## Two symplectic descriptions

Write c for the all-ones vector. If n=2m+1, split off the norm-one line c from the dot product. On its symplectic complement W, a symmetric zero-diagonal A is specified by its alternating self-adjoint block S on W and d=A c in W. Its square has blocks with cross contact S d and inside block S^2+dd*. If A^4=0, the symmetric square G=A^2 satisfies Gc=0 (read diag G^2). Hence Sd=0. Conversely Sd=0 and S^4=0 imply A^4=0 by the block formula. Thus for each S^4=0 there are 2^dim ker S choices of d, one if the square diagonal is to vanish.

If n=2m, put P=I+cc^T, a nonsingular alternating form, and set S=P A. This is a bijection from graph adjacencies to alternating self-adjoint operators for P, with d=S c=A c. Since c^T d=0 and c^T S=d^T, one has
```
A^2 = P(S^2+dd^T).
```
If A^4=0, Gc=0 forces S^2c=0. Under this condition the factor P acts trivially on the displayed sum; S^2d=0 and d^Td=0 make G^2=S^4. Conversely S^4=0 and S^2c=0 suffice, and the diagonal vanishes precisely when Sc=0. On any symplectic conjugacy class of S, c is a fixed nonzero mark in a transitive symplectic space. The proportions of S with c in ker S^2 or in ker S are respectively
```
(2^dim ker S^2 - 1)/(2^(2m)-1),   (2^dim ker S - 1)/(2^(2m)-1).
```
The second fraction proves the stated odd/even transfer by matching it with the number of nonzero d at the same S shape in odd order.

## Exact summation by the four column lengths

The [paired-chain centralizer formula](https://github.com/eliottcassidy2000/math/commit/a0af08c7ef6b082392e7a041cf7a0b85127eb4e8) gives each symplectic orbit. Write s_i for half the number of Jordan chains of length at least i, i=1..4. Then
```
s_1 >= s_2 >= s_3 >= s_4 >= 0,   sum s_i = m.
P_j = product_(a=1..j)(1-4^(-a)),   s_5=0.
```
The full orbit mass is
```
2^(2m^2-2 sum s_i^2) P_m / product_(i=1..4) P_(s_i-s_(i+1)).
```
This follows by dividing |Sp_(2m)(2)| by the centralizer; the endomorphism square sum is sum_i(2s_i)^2. In odd order multiply the mass by 2^(2s_1) for R or 1 for Z. In even order multiply by (2^(2(s_1+s_2))-1)/(2^(2m)-1) for R or (2^(2s_1)-1)/(2^(2m)-1) for Z. Summing proves the all-order counts. For example R_6=1216 and Z_6=256; R_8=1,294,336 and Z_8=262,144.

## Why 1/8 is the actual exponent

Set m=4h+rho, with 0<=rho<4, and s_i=h+x_i. Then x_1>=...>=x_4 and sum x_i=rho, and sum s_i^2 = m^2/4 + sum x_i^2-rho^2/4. On dividing R_n by 2^binom(n,2), the quadratic terms yield 2^(-n^2/8), with no surviving linear term. Specifically, the normalized constants for the two parities are the sums over these integer x of
```
odd n:  2^(rho^2/2-2 sum x_i^2+2x_1-rho/2+1/8) / D(x),
even n: 2^(rho^2/2-2 sum x_i^2+2(x_1+x_2)-rho) / D(x),
D(x) = P_(x_1-x_2) P_(x_2-x_3) P_(x_3-x_4).
```
The remaining ratio P_m/P_(s_4) tends to one at fixed x. All denominators are bounded below by a uniform positive constant, and a Gaussian in the x_i dominates the summands even with the linear mark weights, proving the limiting passage and positivity. The same expansion gives Z_n/R_n = Theta(2^(-n/4)): removing the diagonal mark changes a linear exponent, even though both distributions have the same quadratic exponent.

## Exhaustive replay at small order

The following checks R and Z against every graph up through six vertices, tests the transfer identity, and then computes larger totals by the finite sum.

```js
function product(A,B){return A.map(a=>{let z=0;for(let i=0;i<B.length;i++)if(a>>i&1)z^=B[i];return z;});}
function rank(A,n){A=A.slice();let r=0;for(let j=0;j<n;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function test(G){
 const n=G.length,N=(1<<n)-1;
 let r,k,outside=false;
 if(n%2){r=rank(G,n);k=n-1-2*r;}
 else{
  const T=G.slice(1,-1).map(x=>{let y=x^G[n-1];return y&1?y^N:y;});
  r=rank(T,n);k=n-2-2*r;outside=rank([...T,G[0]],n)>r;
 }
 return {r,k,outside,ok:k>=r%4&&(!outside||r%4===2||k>=4)};
}

const pow=k=>1n<<BigInt(k);
function sp(m){let z=pow((m/2)**2);for(let j=1;j<=m/2;j++)z*=pow(2*j)-1n;return z;}
function csp(a){
 let D=0,L=0,F=0,V=1n;
 for(let j=0;j<a.length;j++){
  const m=a[j],l=j+1;D+=m*l;L+=l*m*(m-1)/2;F+=m*(m+1)/2;V*=sp(m);
  for(let h=0;h<j;h++)L+=m*a[h]*(h+1);
 }
 return pow(D+L-F)*V;
}
function number(n,{r,k,outside}){
 let sum=0n;const odd=n%2,t=csp([k,r]);
 for(let a4=0;2*a4<=r;a4+=2){
  const a3=r-2*a4;if(a3%2||a3>k)continue;
  for(let a2=0;2*a2+a3<=k;a2+=2){
   const a1=k-2*a2-a3;if(a1%2)continue;
   const b=csp([a1,a2,a3,a4]);if(t%b)throw Error('centralizer');
   if(odd){sum+=t/b;continue;}
   const d=outside?pow(k)-1n:1n;
   const u=t/b*(outside?pow(a2+a3)-1n:1n)*pow(a1+a2+a3+a4);
   if(u%d)throw Error('outside');
   sum+=u/d;
  }
 }
 return sum;
}

function roots(n){
 const m=n>>1,D=2*m, odd=n%2, Z=sp(D);let all=0n, alt=0n;
 for(let s4=0;4*s4<=m;s4++)for(let s3=s4;3*s3+s4<=m;s3++)
 for(let s2=s3;2*s2+s3+s4<=m;s2++){
  const s1=m-s2-s3-s4;
  const a=[2*(s1-s2),2*(s2-s3),2*(s3-s4),2*s4], order=csp(a);
  if(Z%order)throw Error('orbit');const mass=Z/order;
  if(odd){all+=mass*pow(2*s1);alt+=mass;continue;}
  const denom=pow(D)-1n,A=mass*(pow(2*(s1+s2))-1n),B=mass*(pow(2*s1)-1n);
  if(A%denom||B%denom)throw Error('mark count');all+=A/denom;alt+=B/denom;
 }
 return [all,alt];
}
for(let n=1;n<=6;n++){
 const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);let all=0n,alt=0n;
 for(let z=0;z<1<<P.length;z++){
  const A=Array(n).fill(0);P.forEach(([i,j],k)=>{if(z>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  const G=product(A,A);if(product(G,G).some(Boolean))continue;
  all++;if(G.every((x,i)=>!(x>>i&1)))alt++;
 }
 if(String(roots(n))!==String([all,alt]))throw Error('brute '+n);
}
for(let m=1;m<=6;m++){const r=roots(2*m+1),e=roots(2*m);
 if(r[0]-r[1]!==((1n<<BigInt(2*m))-1n)*e[1])throw Error('duality');
}
console.log(Array.from({length:12},(_,i)=>[i+1,...roots(i+1).map(String)]));
```
