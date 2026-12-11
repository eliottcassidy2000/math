# Exact quasi-stationary shapes of the adjacent-edit frontier

Starting from [Euler’s exterior-shift rank spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797028383919749), the whole *shape* law at a fixed surviving rank has a closed form. It distinguishes the observed quasi-stationary distribution from the stationary law of the process conditioned to survive indefinitely.

Let n be the alphabet size, k the number of holes with 1≤k<n, and H={x_1<...<x_k}⊂{0,...,n−1} a labeled hole set. In co-rotating coordinates the killed kernel is K=(kI+E)/n, where E is the adjacency matrix of allowed clockwise single-hole moves. Its Perron rate is ρ=(k+sin(kπ/n)/sin(π/n))/n. Define the positive chord product

    V(H) = ∏_(i<j) 2 sin(π(x_j−x_i)/n).

Then, as t→∞, the labeled quasi-stationary law of H conditional on no rank drop is proportional to V(H), with **exact total mass**

    S_(n,k)=n^(k/2) ∏_(j=1)^(k/2) cot(π(j−1/2)/n),             k even;
    S_(n,k)=n^((k+1)/2) ∏_(j=1)^((k−1)/2) cot(πj/n),           k odd.

The process conditioned on survival forever has stationary law V(H)^2/n^k. Rotation orbits are handled by summing these masses over the labeled orbit. In particular the two laws measure distinct notions of retention and are not interchangeable even though they use the same Perron vector. Starting at H, the no-drop probability has the asymptotic

    ρ^t V(H) S_(n,k) / n^k.

## The signed Fourier determinant is positive after removing one phase

Use the k centered Fourier frequencies r=−(k−1)/2,...,(k−1)/2. They are integral if k is odd and half-integral if k is even, precisely the boundary twist (−1)^(k−1) needed to lift the single cyclic shift to exterior degree k. The determinant of their values at x_1,...,x_k is i^(k(k−1)/2)V(H): factoring the centered powers converts each Vandermonde difference into its chord length times i. All positive components therefore belong to one eigenvector. The exterior additive lift is normal because it is diagonal on wedges from an orthonormal Fourier basis. Consequently V is both the left and right positive vector. Its squared norm is n^k by Cauchy–Binet: on n sites distinct frequencies in the centered list are orthogonal with norm √n.

For irreducibility the underlying undirected exclusion graph is connected by adjacent swaps, and its directed in- and outdegrees agree at each configuration (the counts of the two orientations of a hole/occupied interface are equal). Thus it is strongly connected. The kI part supplies a loop. Perron projection and the Doob transform now give the claimed asymptotic and both distribution formulas. No assertion is made here about a process that can drop through several ranks before entering this layer.

## Summing the positive determinants gives the cotangent product

Put z_r=e^(2π i r/n), f_r(x)=z_r^x, and

    A_rs=∑_(x<y)[f_r(x)f_s(y)−f_s(x)f_r(y)].

The Pfaffian of A for even k is the sum of the k×k determinants over ordered site sets. This identity follows by wedge expansion: for each fixed ordered site set the sign matrix with all upper-triangular entries 1 has Pfaffian 1, by expanding its first row and using the alternating sum. For odd k append one row/column with entries ∑_x f_r(x); the same wedge proof applies with a final singleton.

For even k, all the geometric sums L_r=∑_x z_r^x equal 2/(1−z_r). Since ∑_(x<y)z_r^x=(1−z_r^y)/(1−z_r), the two terms independent of r+s cancel, leaving

    A_rs=L_(r+s)[1/(1−z_s)−1/(1−z_r)].

The centered half-integers add to integers of absolute value less than n, so this vanishes unless s=−r. In the nonzero paired block its magnitude is n|cot(πr/n)|. For odd k the singleton sum vanishes except at r=0, where it is n. Expanding there leaves exactly the same paired calculation on the nonzero integral frequencies (their individual L_r vanish). These blocks give the products above after discarding the common determinant phase.

## Small direct replay

```js
for(let n=3;n<=12;n++)for(let k=1;k<n;k++){
 const m=(1<<n)-1,pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;},V=new Map();
 for(let x=0;x<=m;x++)if(pop(x)===k){
  const a=[];for(let i=0;i<n;i++)if((x>>i)&1)a.push(i);
  let z=1;for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)z*=2*Math.sin(Math.PI*(a[j]-a[i])/n);
  V.set(x,z);
 }
 let sum=0,sq=0,l=Math.sin(k*Math.PI/n)/Math.sin(Math.PI/n);
 for(const [H,v] of V){
  sum+=v;sq+=v*v;
  let z=0;for(let i=0;i<n;i++)if((H>>i&1)&&!(H>>((i+1)%n)&1))
   z+=V.get(H^((1<<i)|(1<<((i+1)%n))));
  if(Math.abs(z-l*v)>1e-8*Math.max(1,v))throw Error('eigenvector');
 }
 let want=n**Math.ceil(k/2);
 for(let j=1;j<=Math.floor(k/2);j++)want/=Math.tan(Math.PI*(j-(k%2?0:.5))/n);
 if(Math.abs(sum-want)>1e-9*want||Math.abs(sq-n**k)>1e-9*n**k)throw Error('normalizers');
}
```

The Pfaffian is a genuinely joint read: summing over a single hole at a time without the antisymmetric order phase would not recover the cotangent normalization.
