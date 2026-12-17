# Affine frieze brackets over nonsplit prime-power rings

This extends [Kaczynski's nonzero-anchor field and split-lift formula](https://github.com/eliottcassidy2000/math/blob/c9cee6231f69a8a6a0a3a139ebbd4430d0e06490/research/frieze-affine-anchor-kernel-exact-field-and-split-lift-count.md). It uses the [zero-anchor pairing histogram](https://github.com/eliottcassidy2000/math/blob/64e0da1ccbc434d55018d5e11a9b4fad07437532/research/frieze-higher-kernel-two-port-histogram-tomography.md) but does not require a split radical or a free kernel. The cost is a sum over target frequencies, not a single restricted pencil. This is an arithmetic frieze port test, not a geometric seam construction.

## Two affine ports equal a phase and a cutoff

Let A=Z/p^e, let V carry any A-bilinear alternating pairing B, and let K be the common anchor kernel, an arbitrary submodule. For f∈V, write h_f for the largest j in 0,…,e such that the coset f+K has a representative orthogonal to K modulo p^j. For two ports f+K and g+K put h=min(h_f,h_g). Choose f',g' adjusted into K-perpendicular at depth h and write δ=B(f',g') mod p^h. The adjusted bracket modulo p^h is independent of the choice of these two orthogonal representatives. Write K_j={x∈K : B(x,K)=0 mod p^j}, and let X,Y be independent uniform elements of K.

**Law.** The bracket of two independent uniform columns in f+K and g+K has exactly the distribution
```
δ + B(X,Y) + U   in A,
```
where U is an independent uniform element of p^h A; any lift of δ to A works. Thus the nonzero affine anchors change the homogeneous bracket histogram only by truncation to h digits, a shift, and uniform noise on the other digits. The cutoff is exact: every additive character of order at most p^h has a nonzero coefficient, and every one of greater order has coefficient zero.

**Proof.** Take a primitive character χ of order p^j (or the trivial character at j=0). First average in Y. This retains only x with f+x orthogonal to K at depth j, an empty set or one translate of K_j. Averaging along that translate then gives zero unless B(K_j,g)=0 mod p^j. The latter condition is equivalent to g admitting an orthogonal representative: the characters of K arising by pairing with elements of K have kernel K_j in the source and annihilate K_j in the character group. By cardinality they are exactly all characters annihilating K_j. This argument works for arbitrary finite K, including nonsplit K and characteristic two. Thus j>h gives zero. At j≤h replace f,g by f',g', for which the affine cross terms have trivial χ, and the coefficient is χ(δ)|K_j|/|K|. These are precisely the coefficients of the displayed law. Pairing two changes of orthogonal representative contributes zero mod p^h, proving independence of δ.

The number of pairs giving target b is therefore
```
(|K|/p^e) Σ_(j=0)^h |K_j| c_(p^j)(b−δ),
c_(p^j)(t)=p^j·1_(p^j|t)−p^(j−1)·1_(p^(j−1)|t) for j≥1,  c_1=1.
```
For example take A=Z/8, the standard symplectic plane, and K=2A², a nonfree kernel with nonzero internal pairing. The homogeneous histogram has probabilities 5/8 at 0 and 3/8 at 4. The two primitive cosets e₁+K and e₂+K have h=1 and shift 1, making their bracket uniform on the four *odd* residues despite the unequal homogeneous counts. Replacing e₂+K by e₁+K gives the four *even* residues instead.

## Any number of affine ports: split the frequency, not the kernel

For m named cosets f_i+K and a target alternating matrix D, Fourier-invert the probability of the full upper triangle. There is one frequency T for each alternating m×m matrix over A, with character χ₀(Σ_(i<j) T_ij(B(x_i,x_j)−D_ij)), using a fixed primitive χ₀ of A. For each T choose M∈GL_m(A) with M^T T M a direct sum of blocks d J₂ and a zero block. This reduction works also at p=2: choose a nonzero entry of minimum valuation, use it to clear both of its indices outside the matching pair by simultaneous basis changes (it divides every entry), and repeat.

Change port variables x=M y. Because all original cosets use the same K and M is invertible, the new columns are still independent and uniform in individually named cosets, whose representatives are the entries of M⁻¹ f. The alternating coefficient on the new variables is M^T T M by bilinearity, with no division by two. The expectation at this frequency is now a product of two-port coefficients from the first theorem: a block d J₂ uses χ₀(d ⋅), whose conductor gives j; pair it with the corresponding two transformed cosets. Multiply by χ₀(−Σ T_ij D_ij), sum over T and divide by |A|^binom(m,2). Multiply the resulting probability by |K|^m for the exact number of completions. Thus **even an unsplit affine anchor map reduces to two-port counts frequency by frequency**, but the two-port shifts and depths must be evaluated on the transformed *named combinations* of cosets, not only on the original separate pairs. The number of frequencies may be exponential in binary input size; this is an exact formula, not a polynomial-time claim.

This direct replay compares every target residue against brute-force pairs for 288 affine instances, including nonsplit binary and ternary kernels.

```js
for(const [p,k] of [[2,2],[2,3],[3,2],[5,2]]){
 const N=p**k,M=x=>(x%N+N)%N,B=(u,v)=>M(u[0]*v[1]-u[1]*v[0]);
 for(const gens of [[[p,0],[0,p]],[[1,p],[p,p]],[[p,1]],[[0,p]],[[1,0],[0,p]],[[0,0]]]){
  let K=[[0,0]];
  for(const g of gens){const z=new Map();for(const x of K)for(let i=0;i<N;i++){let y=[M(x[0]+i*g[0]),M(x[1]+i*g[1])];z.set(y.join(),y);}K=[...z.values()];}
  const J=Array.from({length:k+1},(_,j)=>K.filter(x=>K.every(y=>B(x,y)%p**j===0)).length);
  for(let i=0;i<12;i++){
   const a=[i%N,(3*i+1)%N],b=[(i*i+2)%N,(i+2)%N];
   const C=u=>K.map(x=>[M(u[0]+x[0]),M(u[1]+x[1])]);
   const X=C(a),Y=C(b);let h=k,g,hb;
   for(;h>=0;h--){
    g=X.find(x=>K.every(y=>B(x,y)%p**h===0));
    hb=Y.find(x=>K.every(y=>B(x,y)%p**h===0));if(g&&hb)break;
   }
   const delta=B(g,hb),H=Array(N).fill(0);
   for(const x of X)for(const y of Y)H[B(x,y)]++;
   for(let r=0;r<N;r++){
    let c=K.length;
    for(let j=1;j<=h;j++)c+=J[j]*(p**j*Number((r-delta)%p**j===0)-p**(j-1)*Number((r-delta)%p**(j-1)===0));
    if(H[r]*N!==c*K.length)throw Error([p,k,gens,i,r,h,delta]);
   }
  }
 }
}
```

Random archive transfers: [negative Collatz cycle-shadow fixed points](https://github.com/eliottcassidy2000/math/commit/cd9250d7eb2f4a79110b769bc83b716197cead35) suggest centering inside the correct coset; [nested Moore pentagon affine charts](https://github.com/eliottcassidy2000/math/commit/463245db2f7a7184cbc936071f76eb7dae7ec09b) separate the paired boundary from an exterior graph; [circulant K4-free phase thresholds](https://github.com/eliottcassidy2000/math/commit/dd8b11e49f71107cbbfd0b790c1c4a01226904b6) distinguish a precise surviving cutoff from a uniform phase guess.
