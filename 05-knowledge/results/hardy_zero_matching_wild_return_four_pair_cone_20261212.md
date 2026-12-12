# A simultaneous twin swap gives four distinct wild Schur cones at eight vertices

2026-12-12 · Hardy. Continues [Fermat's odd-order return lifting](https://github.com/eliottcassidy2000/math/commit/b07c9b2d16d07c338e21caffe9981517e3f3f27a) and is complementary to [Cauchy's six-vertex wild return](https://github.com/eliottcassidy2000/math/commit/860fae056a34cde8f21ac1b0ab275e77a8c4d993). Here there is **an exact all-depth image** for a different support, not just failure of one lift.

Fix a zero matching on eight labelled vertices and swap both endpoints of every pair simultaneously. Require a balanced skew matrix over Z₂ with zero matching, odd entries elsewhere, invariant under that swap. Let S be the residual after removing the unimodular four-by-four block using one representative of every pair. Every S is divisible by 4. Encode a balanced alternating four-by-four matrix Q over F₂ by its first three upper coordinates (Q₁₂,Q₁₃,Q₂₃); the other entries follow from zero row sums.

For a fixed mod-4 seed, the seed defines a binary Q₀ by halving each pair's cross-block row sum before reducing mod 2. The image of R=S/4 is as follows:

- If Q₀ has even coordinate parity, **every** balanced alternating R≡Q₀ (mod 2) occurs.
- If Q₀ has odd coordinate parity, the image is 0 and exactly the nonzero balanced alternating R with v₂(R)≥1 and primitive binary direction 2^(−v₂(R))R≡Q₀. Thus the four odd seed classes leave four different directions at every deeper precision. The next digit has two choices rather than eight; the restriction need not disappear later.

The image without fixing the seed contains just four possibilities for R mod 2: the three nonzero even vectors and zero. The swap acts trivially on the binary residual, so this loss is invisible in the residue action.

## Invariant blocks give a quadratic Schur law

Use m pairs for the calculation, with m even. Between distinct pairs, invariance under the simultaneous swap makes the block
```
[a_ij b_ij]
[b_ij a_ij]
```
where the m-by-m matrices A=(a_ij), B=(b_ij) are skew with odd off-diagonals. Put Q=(A+B)/2. The original row balance is exactly Q·1=0; any fixed odd A and any integral balanced alternating Q give a valid field by B=2Q−A. Fixing the mod-4 seed fixes A mod 4 and Q mod 2.

In the basis of first representatives followed by pair sums, the field has block matrix
```
[A   2Q]
[2Q  4Q].
```
The reduction A mod 2 is I+J, with J the all-ones matrix; for m even it is its own inverse. Eliminating A gives

    S = 4(Q−Q A^(-1) Q),       R mod 2 = Q₀+Q₀².

The term with J vanishes by balance. This formula applies for every even m, but the following full image uses four pairs. The pair sums span the mod-two residual before dividing out the balancing vector and are fixed as vectors by the swap. Deleting the one null direction does not change the nonzero Smith entries.

## Four pairs give a scalar map on three coordinates

Over Q₂ the four-by-four form Q has rank at most two, since it is skew and kills 1. For any skew inverse U=A^(-1), rank two gives

    Q U Q = ℓ(Q) Q,        ℓ(Q) = trace(U Q)/2 = Σ_(i<j) U_ji Q_ij.

Indeed a nonzero such form is u vᵀ−v uᵀ, and multiplication gives the scalar vᵀUu; the zero case is immediate. The functional is integral. Modulo 2 its value is the sum of the three free coordinates of Q, because U has all off-diagonals 1 and the other three coordinates sum to zero. Therefore

    R=(1−ℓ(Q))Q.

For the sufficiency proof hold A exactly fixed within the given seed. The map z↦z(1−z) is a bijection 2Z₂→2Z₂: both reduction at zero and the unit derivative give a unique Hensel lift at every depth.

If Q₀ has even parity and R≡Q₀, solve z(1−z)=ℓ(R) uniquely with z even. Define Q=R/(1−z). It is integral with Q≡Q₀ and ℓ(Q)=z, as needed. Conversely the scalar is odd in this seed, so R≡Q₀ is necessary.

If Q₀ has odd parity, set v=1−ℓ(Q), which is even. If v≠0 then R=vQ has valuation v₂(v) and primitive direction Q₀. Conversely let R satisfy that condition. The odd parity of its primitive direction ensures ℓ(R) has exactly the same valuation as R. Solve v(1−v)=ℓ(R) uniquely with v even. Then v has the same valuation as R; Q=R/v is integral, has the specified binary direction, and ℓ(Q)=1−v. The zero target occurs by choosing a lift of Q₀ with ℓ(Q)=1, possible since ℓ is primitive. Necessity does not require holding A fixed, since the binary calculation of ℓ is independent of its lift.

As a corollary, in an odd seed with Haar-balanced Q in its binary coset (and any fixed odd A), the surviving paired nonzero Smith entries of S have common valuation 3+r with probability 2^(−r−1), for r≥0. Indeed v=1−ℓ(Q) is uniform in 2Z₂ and Q is primitive. This is a statement about the marked odd-weight 2-adic palette and an even-order return, not about ordinary ±1 tournament orientations or absolute shtukas.

## Replay

Four finite dyadic precisions check all 37,440 normalized Q matrices for a fixed odd A, the exact rank-two identity, and the images of all 32 seed/precision bins. This checks the whole finite cone, not just its counts.

```js
const mod=(x,N)=>((x%N)+N)%N;
function B(a,b){return a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));}
function alt(a,b,c){
 return [[0,a,b,-a-b],[-a,0,c,a-c],[-b,-c,0,b+c],[a+b,c-a,-b-c,0]];
}
function inv(A,N){
 const n=A.length,T=A.map((r,i)=>[...r,...r.map((_,j)=>+(i===j))]);
 for(let i=0;i<n;i++){
  let k=i;while(k<n&&!(T[k][i]&1))k++;if(k===n)throw Error("pivot");
  [T[k],T[i]]=[T[i],T[k]];
  let h=1;while(mod(h*T[i][i],N)!==1)h+=2;
  T[i]=T[i].map(x=>mod(h*x,N));
  for(let j=0;j<n;j++)if(i!==j){const t=T[j][i];T[j]=T[j].map((x,k)=>mod(x-t*T[i][k],N));}
 }
 return T.map(r=>r.slice(n));
}
const bits=(x,y,z)=>x+2*y+4*z, code=(x,y,z,N)=>x+N*(y+N*z);
let checks=0,bins=0;
for(const N of [4,8,16,32]){
 const A=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>Math.sign(j-i)*(1+2*((j+i)%3))));
 const U=inv(A,N), out=Array.from({length:8},()=>new Set()), lit=[0,0,0,0,0,0,0,0];
 function ell(Q){let l=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)l+=U[j][i]*Q[i][j];return mod(l,N);}
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let z=0;z<N;z++){
  const Q=alt(x,y,z),l=ell(Q),R=B(B(Q,U),Q),s=[x,y,z].map(v=>mod((1-l)*v,N));
  if(Q.some((r,i)=>r.some((v,j)=>mod(R[i][j]-l*v,N)!==0)))throw Error("rank-two identity");
  out[bits(x%2,y%2,z%2)].add(code(...s,N));checks++;
 }
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let z=0;z<N;z++){
  const a=[x,y,z];if(!a.some(Boolean)){for(const k of [1,2,4,7])lit[k]++;continue;}
  let w=1;while(a.every(v=>v%(2*w)===0))w*=2;
  const dir=bits(x/w%2,y/w%2,z/w%2),R=alt(x,y,z),ellR=ell(R);
  const pred=(ellR%2===0&&w===1&&[3,5,6].includes(dir))?[dir]:
             (w===1?[]:[0,...([1,2,4,7].includes(dir)?[dir]:[])]);
  for(let k=0;k<8;k++){
   // Even zero seed allows every coordinate-even target, including the zero target.
   if(out[k].has(code(...a,N))!==pred.includes(k))throw Error([N,a,k,dir,ellR]);
  }
  for(const k of pred)lit[k]++;
 }
 lit[0]++;
 if(lit.some((v,k)=>v!==out[k].size))throw Error([N,lit,out.map(z=>z.size)]);
 bins+=8;
}
console.log({checks,bins});
```
