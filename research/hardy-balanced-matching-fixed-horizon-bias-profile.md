# Fixed-horizon bias profiles for balanced slab refresh

This extends [Lagrange's two-refresh crossover](https://github.com/eliottcassidy2000/math/blob/d39a6e7e585ace01778b19cdf82f2f9f2142b50e/research/lagrange-balanced-matching-weak-bias-two-step-crossover.md), using [Euclid's biased spectrum](https://github.com/eliottcassidy2000/math/blob/ca0c66f66000e504c0ac8ed93b5594082ebb861c/research/euclid-biased-slab-matching-spectral-crossover.md) and the [fair TV profile](https://github.com/eliottcassidy2000/math/blob/318e3f236efebf890c7e52bc78c24cbdbc322189/research/hardy-balanced-slab-matching-refresh-exact-tv.md). The carrier is the balanced m-subset slice of 2m names. Its marked state distinguishes the two shores. The opposition quotient identifies them.

Fix an integer t>=2. At refresh i, choose a fresh uniform cross-shore matching and retain each old endpoint independently with probability (1+q_i)/2. Suppose m^(1-1/(2t)) q_i -> c_i for each i. From a fixed initial set, with G standard normal, the full and opposition-quotient TV distances from their respective stationary laws satisfy

    m^(t-1) TV_full -> (1/2) E | sqrt(2)(product c_i)G + 2^(-t)(G^2-1) |
    m^(t-1) TV_opp  -> 2^(1-t) phi(1).

Thus the constant-bias crossover scale at t=3 is m^(-5/6), and at t=4 it is m^(-7/8), unlike the one-operator spectral crossover at order m^(-1). At any finite m, changing signs of biases either preserves the final law or complements it, according to the parity of the changes, and leaves TV unchanged. A single fair refresh kills all odd layers exactly, even if the other refreshes are biased. The latter observation holds outside the asymptotic window too.

## Proof

All kernels have the same Johnson decomposition. For Z=2|X intersection Y|-m and v=m^2/(2m-1), the first two normalized zonals are Z/m and (Z^2-v)/(m^2-v). Their multiplicities are 2m-1 and m(2m-3). Their eigenvalues in update i are q_i and q_i^2+(1-q_i^2)/(2m). Consequently m^(t-1) times the first zonal density term is asymptotically sqrt(2)(product c_i) G; the second is asymptotically 2^(-t)(G^2-1) because q_i^2=o(1/m). Both use the same Z/sqrt(v), whose law tends to G with bounded fourth moments by the hypergeometric overlap law. Uniform integrability therefore permits the absolute-value expectation.

For the tail let d_j be the multiplicity and lambda_j(q) the eigenvalue. Lagrange's two-refresh higher-layer estimate gives sum_{j>=3} d_j lambda_j(q)^4 = O(m^(-4)) uniformly for |q|<=C m^(-3/4), as is explicit from the bounds in that proof. All q_i here obey this window. Cauchy–Schwarz gives the same O(m^(-4)) bound for sum_{j>=3} d_j lambda_j(q_1)^2 lambda_j(q_2)^2. Euclid's maximum-eigenvalue result bounds every remaining nonconstant multiplier in absolute value by O(m^(-1+1/(2t))). So the L2 tail is O(m^(-t+(t-2)/(2t))), which multiplied by m^(t-1) tends to zero. This uses only fixed t.

Complement acts by (-1)^j on degree j. This proves the single-fair statement and annihilates the first density term on the quotient. Alternatively, P_{-q} is P_q followed by complement, which commutes with every update. Integration gives E|G^2-1|=4 phi(1). For nonzero product c_i the full constant is strictly larger than the folded one: pair G and -G to get the expectation of the maximum of the absolute linear and quadratic terms; near G=1 the first strictly exceeds the second.

## Independent finite radial replay

Given current overlap k with the start, let A count matching pairs having both endpoints in the start. The matching gives A~Hypergeom(m,m-k,k). Conditional on A=a the next overlap is a+Bin(k-a,p)+Bin(m-k-a,1-p) with independent binomials and p=(1+q)/2. This gives direct distribution propagation without eigenvalues. The quotient is computed by averaging the probabilities at k and m-k. At m=128 the scaled (full,folded) TVs are (0.568065,0.074768) at t=3 with all c_i=1, (0.069330,0.069330) with c=(1,-1,0), and (0.564138,0.036557) at t=4 with all c_i=1. Changing one c from +1 to -1 at t=3 leaves both TVs unchanged to within 3e-11 across m=32,64,128.

```js
function replay(m,t,cs){
 const C=Array.from({length:m+1},(_,i)=>Array(i+1).fill(1));for(let i=2;i<=m;i++)for(let j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];const b=(n,k)=>C[n][k]??0;
 const st=C[m].map(x=>x*x);let z=st.reduce((a,b)=>a+b,0);for(let i=0;i<=m;i++)st[i]/=z;
 let v=Array(m+1).fill(0);v[m]=1;
 for(const c of cs){const q=c*m**(-1+1/(2*t)),p=(1+q)/2;
 const bp=Array.from({length:m+1},(_,n)=>C[n].map((x,j)=>x*p**j*(1-p)**(n-j)));
 const w=Array(m+1).fill(0);
 for(let k=0;k<=m;k++)if(v[k])for(let a=0;a<=Math.min(k,m-k);a++){
 const mass=v[k]*b(m-k,a)*b(k,a)/b(m,k), L=k-a,R=m-k-a;
 for(let j=0;j<=L;j++)for(let l=0;l<=R;l++)w[a+j+l]+=mass*bp[L][j]*bp[R][R-l];
 }
 v=w;
 }
 const s=m**(t-1),sum=xs=>xs.reduce((x,y)=>x+y,0);
 return [s*sum(v.map((x,i)=>Math.abs(x-st[i])))/2,s*sum(v.map((x,i)=>Math.abs((x+v[m-i])/2-st[i])))/2,sum(v)];
}
for (const m of [32,64,128])
  for (const cs of [[1,1,1],[1,-1,1],[1,-1,0],[1,1,1,1]])
    console.log(m,cs,replay(m,cs.length,cs));
```

This concerns the matching refresh on the slab, not a theorem about prime gaps, tournament isomorphism counts, or automorphism-tower stabilization.
