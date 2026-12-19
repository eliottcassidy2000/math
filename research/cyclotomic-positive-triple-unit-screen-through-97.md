# A triple test excludes positive monomial K5 banks at prime clocks 7 through 97

For every prime 7≤q≤97, exact norm calculation shows that a sum of three distinct q-th roots of unity is a unit if and only if its exponents are a three-term arithmetic progression modulo q. This is a finite calculation, not a claim for all primes.

Normalize the exponents to 0,1,k by translating and scaling, which preserve unit status. The progression choices for k are 2, (q+1)/2, q−1. Their unit property also has a proof independent of computation: up to a root of unity the sum is (1−z^(3d))/(1−z^d), with the same numerator and denominator norms q.

There is no four-element set all of whose triples are progressions for q≥7. Normalize one progression to 0,1,2. A fourth exponent satisfying the tests on {0,1} and {0,2} must lie in {−1,1/2} intersection {−2,4}. The only possibility for these primes is 1/2=4 at q=7, and {1,2,4} is not a progression there. Consequently no four distinct unsigned monomials at the tested clocks have all their subset sums units. Repeated positive exponents fail already on a pair. This rules out even K5 at those clock sizes in that restricted chart (not K4, which only has three nonroot vertices). Signed choices and unrestricted charges are separate problems.

## Exact verifier

```javascript
for (let q=7;q<=97;q++) {
 if (Array.from({length:q-2},(_,i)=>i+2).some(d=>q%d===0)) continue;
 const N=q-1;
 function norm(k) {
  const M=Array.from({length:N},()=>Array(N).fill(0n));
  for(let j=0;j<N;j++)for(let c of [0,1,k]){
   let r=(c+j)%q;if(r===N)for(let i=0;i<N;i++)M[i][j]--;else M[r][j]++;
  }
  let d=1n,sign=1n;
  for(let j=0;j<N-1;j++){
   let k=j;while(k<N&&!M[k][j])k++;
   if(k===N)return 0n;
   if(k!==j){[M[k],M[j]]=[M[j],M[k]];sign=-sign;}
   let p=M[j][j];
   for(let a=j+1;a<N;a++){
    for(let b=j+1;b<N;b++)M[a][b]=(p*M[a][b]-M[a][j]*M[j][b])/d;
    M[a][j]=0n;
   }d=p;
  }return sign*M[N-1][N-1];
 }
 const cache=new Map();
 for(let k=2;k<q;k++){
  let i=1,h=1;while(i*k%q!==1)i++;while(h*(1-k+q)%q!==1)h++;
  let key=Math.min(k,q+1-k,i,h,(q+1-i)%q,(q+1-h)%q);
  if(!cache.has(key))cache.set(key,norm(key));
  const z=cache.get(key), ap=[2,(q+1)/2,q-1].includes(k);
  if((z===1n||z===-1n)!==ap)throw Error([q,k,z]);
 }
}
```

The matrix is multiplication by 1+z+z^k in the integral basis 1,z,...,z^(q−2), reduced by the cyclotomic relation. Bareiss elimination computes its determinant (the exact field norm), with no approximations.
