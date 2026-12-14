# A tied tournament seam reads the entire characteristic polynomial

The [independent-switch Pfaffian chart](https://github.com/eliottcassidy2000/math/commit/d4ac884bab1f5d5a2a1fedb5f867c0e1b556a508) recovers every individual minor by a separate character. Tying the switches across a **single marked matching** has a different use: it projects exactly onto principal minors, and one bias parameter aggregates them into the coefficients of a characteristic polynomial. One added anchor pair and one pad pair suffice for arbitrary binary matrices, including diagonal bits. The invariant is smaller than the independent-switch chart.

## The diagonal projection

Let B be an n by n sign matrix, U the skew adjacency matrix of the transitive tournament in each layer, and D_s a diagonal switch matrix. Use the signed Pfaffian of the genuine two-layer tournament with blocks
```
S_B(s,t) = [[D_s U D_s, B], [−Bᵀ, D_t U D_t]].
```
The common matching uses the same internal order on both sides. Let s be uniform and t=s·u coordinatewise. Then exactly
```
E_s Pf S_B(s,su) = sum_{I even} sigma(n−|I|) det B[I^c,I^c] prod_{i∈I} u_i,
sigma(k)=(-1)^(k(k−1)/2).
```
To see it, classify Pfaffian matchings by the two sets of vertices internally matched. Each is even. Their two characters become one on the symmetric difference under the common switch, so the uniform average kills precisely the unequal sets. Both transitive internal Pfaffians are one in induced order. The two block-move signs square to one, leaving the cross matching sign sigma(n−|I|). This specializes [Ishikawa–Wakayama's minor-summation mechanism](https://arxiv.org/abs/math/0312358) to a diagonal character projection. With uniform +1 twist, the answer is the real part of det(I+iB) for n even and the imaginary part for n odd.

## The two parity channels on one marked tower

Given an m by m binary matrix M, take B₀=J−2M bordered by an all-ones row and column (anchor b), including +1 at their corner. Then pad by another all-ones row and column (pad p) to obtain B₁. Keep a sign twist u on each matched pair. The ordinary twists are independent with common mean z, the anchor twist is uniform, and the pad twist, when used, is uniform. Define the two reads:

- F₀(z) uses B₀ and the unweighted mean of the tied Pfaffian. It is the induced read obtained by deleting the pad pair from the larger tower.
- F₁(z) uses B₁, with the same mean but weighted by u_p.

Averaging over u_b forces b outside I, i.e. inside the chosen minor. Weighting by u_p forces p inside I, i.e. outside the minor. So both channels see exactly the bordered minors on ordinary subsets J together with b. The border converts such a minor to (−2)^k det M[J,J], k=|J|, by subtracting its last row from each other row. The even condition on I selects k≡m (mod 2) in F₀ and k≡m+1 (mod 2) in F₁. Since sigma(k+1)(−2)^k=sigma(k)2^k, we get
```
F₀(z)+F₁(z) = sum_{k=0}^m sigma(k) 2^k e_k(M) z^(m−k),
e_k(M) = sum_{|J|=k} det M[J,J].
```
Thus the characteristic polynomial is obtained by exact known signed rescaling of the coefficients. Both channels are genuinely in the same marked tournament deletion tower on at most 2m+4 vertices. They do not require recomputing the full two-variable Walsh table.

One can interpolate from m+1 distinct biases in [0,1]. There is also an exact **one-bias** version if exact arithmetic of unrestricted precision is available: take integer B>2·4^m·m^(m/2)+1 and z=1/B, then multiply the combined read by B^m. Its balanced base-B digits are precisely the signed coefficients sigma(k)2^k e_k(M). The bound follows by Hadamard and summing the principal minors. This is one rational mean, not one physical sample, and says nothing about efficient estimation of that mean.

## What the matching keeps, and what it forgets

Simultaneous row-column relabeling preserves the characteristic coefficients, while an independent permutation on just the right register changes which principal minors are being observed. To interpret a different registration as the characteristic polynomial of a column-permuted matrix, transport the right transitive order along with it; forgetting that order forgets the sign convention. The [registered seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aa953b5b8806f65aae93f85779a67f59b20ef257) is the needed finite-base bookkeeping. The older [Walsh diagonalization of tournament observables](https://github.com/eliottcassidy2000/math/commit/44fed6e3d5c91c12dabdf1ea8c63522b3e748581) motivated grading by surviving character degree; its observable was Hamiltonian paths, not Pfaffians.

This readout does not recover a marked matrix: for example the zero two-by-two matrix and the one-entry strictly upper triangular matrix give identical F₀,F₁ but differ in an individual minor. At primes dividing 2, the signed integral coefficient extraction and division by the known power of 2 must precede reduction; the formula does not provide a direct characteristic-two Pfaffian read. Nor does it identify finite registered data with an absolute shtuka.

## Exact replay

The replay checks both parity channels on six binary matrices and three rational biases. It sums actual signed tournament Pfaffians and compares with directly computed principal minors, without numerical averaging.

```js
const sig=n=>n*(n-1)/2%2?-1n:1n;
function det(A){
 if(!A.length)return 1n;
 return A[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);
}
function pf(A){
 const memo=new Map([[0,1n]]);
 function rec(mask){
  if(memo.has(mask))return memo.get(mask);
  const u=mask&-mask,i=31-Math.clz32(u);let b=mask^u,k=0,z=0n;
  for(let c=b;c;c&=c-1){const v=c&-c,j=31-Math.clz32(v);z+=(k++%2?-1n:1n)*A[i][j]*rec(b^v);}
  memo.set(mask,z);return z;
 }
 return rec((1<<A.length)-1);
}
function paired(B,s,t){
 const n=B.length,A=Array.from({length:2*n},()=>Array(2*n).fill(0n));
 for(let i=0;i<2*n;i++)for(let j=i+1;j<2*n;j++){
  const x=j<n?s[i]*s[j]:i>=n?t[i-n]*t[j-n]:B[i][j-n];
  A[i][j]=x;A[j][i]=-x;
 }
 return pf(A);
}
function actual(M,par,num,den){
 const m=M.length,n=m+1+par,b=m;
 const B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<m&&j<m?1n-2n*M[i][j]:1n));
 const F=k=>Array.from({length:n},(_,i)=>k>>i&1?-1n:1n);
 let total=0n;
 for(let i=0;i<1<<n;i++){
  const s=F(i);
  for(let j=0;j<1<<n;j++){
   const u=F(j),v=s.map((x,k)=>x*u[k]);let w=1n;
   for(let r=0;r<m;r++)w*=den+u[r]*num;
   if(par)w*=u[n-1];
   total+=w*paired(B,s,v);
  }
 }
 return total;
}
function expect(M,par,num,den){
 const m=M.length,n=m+1+par;let z=0n;
 for(let a=0;a<1<<m;a++){
  const S=Array.from({length:m},(_,i)=>i).filter(i=>a>>i&1),k=S.length;
  if((m-k)%2!==par)continue;
  z+=sig(k)*2n**BigInt(k)*det(S.map(i=>S.map(j=>M[i][j])))*num**BigInt(m-k)*den**BigInt(k);
 }
 return z*(1n<<BigInt(2*n));
}
const boards=[[[0]],[[1]],[[0,1],[1,0]],[[1,1],[0,1]],[[0,1,1],[0,0,1],[1,1,0]],[[1,1,0],[0,1,1],[1,0,1]]].map(M=>M.map(r=>r.map(BigInt)));
for(const M of boards)for(let parity=0;parity<2;parity++)for(const [num,den] of [[0n,1n],[1n,2n],[1n,1n]]){
 const a=actual(M,parity,num,den),b=expect(M,parity,num,den);if(a!==b)throw Error([M,parity,num,den,a,b]);
}

```
