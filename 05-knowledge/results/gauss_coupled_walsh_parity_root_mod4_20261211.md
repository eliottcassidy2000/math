# Exact mod-four root coupling and improved three-block Walsh bounds

This combines [Euler's parity-grid gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1797026258088689), [Kaczynski's mod-eight analytic optimization](https://github.com/eliottcassidy2000/math/commit/c57f295fe08fae6e4190da4c4e7021bd70d81578), [Erdős's exact rank-ten three-block result](https://github.com/eliottcassidy2000/math/commit/671e4164d58cb59ed2e00782b2d91f87e097ed6a), and [Weil's rank-twelve witnesses](https://github.com/eliottcassidy2000/math/commit/4f8c7d1e78bc68b345487bdda155d4472278066a). The mod-four projection can be solved *after* taking roots. Combine it with the stronger, local mod-eight shape constraints. At rank twelve the unrestricted-over-splits three-Hamming-block optima are exactly **436 and 364** by matching Weil's witnesses. At rank sixteen the floors rise to **8586 and 9654**. This is only for three independent-bit Hamming blocks, not unrestricted Walsh repair.

## Exact projected root image at every number of blocks

Write the block weights as k=r+2t, r in {0,1}^b. Let N denote the sum of k and fix the quadratic parity phase by taking w0=binom(N,2)+eps. A permissible perturbation U=w−w0 has ordinary Newton coefficient of index μ a multiple of 2^max(1,|μ|−2). All coefficients of degree at least four therefore vanish mod four. This includes finite block weights by their unique block-binomial interpolation, padded by zero coefficients beyond the individual block lengths.

Modulo four, w(r+2t)=A_r+Σ_i B_{r,i} t_i. Write R=Σr_i and put A0(r)=binom(R,2)+eps, B0(r)=2R+1. The exact possible shifts are

    A_r=A0(r)+2P(r),
    B_{r,i}=B0(r)+2L_i(r),

where P has Boolean algebraic degree at most three and the L_i are affine over F2. To see this, U(r)/2 is read by the squarefree Newton coefficients, since binom(r_i,j)=0 for j≥2. Also Δ₂,i U = (2Δ_i+Δ_i²)U = Δ_i² U mod four, so the transmitted slope correction uses exactly the coefficients at 2e_i and 2e_i+e_j, including 3e_i. These slots are disjoint from each other for different i, and from the squarefree slots. Thus the shifts are independent and every choice is achievable when each block length is at least three. If some block is shorter these conditions remain necessary (the relaxed coefficient choices may be unavailable).

Solve for t_b = a(r)+Σ_{i<b} m_i(r)t_i modulo four. Put a0(r)=−A0(r)/B0(r) mod four, with B0 odd. The exact image is

    a(r)=a0(r)+2P'(r),      deg_F2 P'≤3,
    m_i(r)=−1+2L'_i(r),    deg_F2 L'_i≤1.

Indeed the slopes arise from negative ratios of odd coefficients, so L'_i=L_i+L_b. The constant correction to a0 is P+(A0 mod 2)L_b, and A0 mod 2 is a degree-two Boolean polynomial. Conversely set L_b=0 and fit the desired P' and L'_i directly. There are exactly 2^(Σ_{j=0}^min(3,b) binom(b,j)+(b−1)(b+1)) compatible simultaneous charts if all block lengths are at least three. This is 2^16 for three blocks, instead of the 2^24 charts allowed by independent parity grids. There are just 2^8 slope choices; choose constants independently in the three-block case.

## Matching local mod-eight data to the coupled low bits

On each of the eight grids use the local mod-eight normal form from Kaczynski, writing the last variable as a+Bx+Cy+Dx²+Exy+Fy², with B,C odd, D,F even, and E a multiple of four. Its two mod-four slopes are B+D and C+F, because even multiples of x² equal those of x modulo four. For each slope pair retain only the largest removable weight over all local mod-eight choices and the two possible mod-four constant bits. The global mod-four restriction says the two slope bits independently follow one of sixteen affine functions on the three-bit parity cube. One can then maximize the sum over just 256 simultaneous slope assignments. We still relax coupling in higher bits. For an output residue we charge the most populous shell in that residue, even if its higher digits would not match the actual root, so it remains a rigorous floor. A short block is permitted by the extension argument; a frozen coordinate can simply be evaluated at zero.

Minima over all unordered positive splits, in quadratic and complemented phase order:

| Rank | Coupled floors |
|---:|---:|
| 10 | 66, 82 |
| 12 | 436, 364 |
| 14 | 2103, 1821 |
| 16 | 8586, 9654 |
| 18 | 38950, 42838 |
| 20 | 185932, 172084 |
| 22 | 795218, 746098 |
| 24 | 3190356, 3364828 |
| 26 | 13500228, 14122532 |
| 28 | 58898856, 56667160 |
| 30 | 244397085, 236347100 |

At rank ten this gives a short independent lower certificate matching the previous witnesses. At rank twelve the 436 witness uses 2+5+5 and the 364 witness 4+4+4. Subsequent rows are floors only.

## The mod-eight quadratic tensor is common to every grid

There is another inexpensive coupled bit. For any order-two step-two Newton coefficient of w, its difference between two base parity vectors is zero modulo eight: an additional ordinary difference on (2Δ+Δ²)^α raises the total to at least three, and each expansion term of original order d carries an extra factor 2^(4−d), meeting the ordinary order d+1 budget. Thus the coefficients of binom(t_i,2) and t_i t_j in the step-two weight are a single common tensor, divisible by four. Substitute the mod-four affine root into this tensor to solve at precision eight; contributions of its mod-eight correction vanish in these quadratic terms. All input slopes of the substituted output are odd. Modulo two, the quadratic Newton coefficients of binom(a+Σm_i t_i,2) are m_i² and m_i m_j, all 1, independent of a and of the odd m_i. In products t_i(a+Σm_j t_j) the top mixed coefficients likewise depend only on m_j mod 2; t_i² reduces to t_i mod 2. Therefore the quadratic Newton coefficients of the *root* modulo eight are also the same across r. In the displayed quadratic normal form these shared coefficients are 2D,E,2F. Enumerate eight choices for their common bits, then the same 256 affine-slope choices. This improves the second phase at ranks 18,24,26 to 42854,3373740,14164012 and the first phase at ranks 20,22,28,30 to 186166,796914,59081640,245168476. Other rows stay unchanged. To replay, replace bound in the program with:

```js
function bound(n,A,B,C,eps){
 const cf=a=>{const r=[1];for(let i=0;i<a;i++)r.push(Math.round(r[i]*(a-i)/(i+1)));return r};
 const ws=[A,B,C].map(cf);
 let total=0;
 const caps=Array.from({length:8},()=>Array(32).fill(0));
 for(let m=0;m<8;m++){
  const r=m&1,s=m>>1&1,t=m>>2&1;
  const [L,M,R]=ws.map((ar,i)=>ar.filter((_,j)=>(j&1)===(m>>i&1)));
  const h=(eps^(((r+s+t)*(r+s+t-1)/2)&1));const Y=Array(8).fill(0);
  for(let i=0;i<R.length;i++)Y[i&7]=Math.max(Y[i&7],R[i]);
  for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)for(let z=(h^((x+y)&1));z<R.length;z+=2)total+=L[x]*M[y]*R[z];
  for(let a=h;a<8;a+=2)for(let b=1;b<8;b+=2)for(let c=1;c<8;c+=2)
  for(let d=0;d<4;d+=2)for(let e=0;e<8;e+=4)for(let f=0;f<4;f+=2){
   let v=0;for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)v+=L[x]*M[y]*Y[(a+b*x+c*y+d*x*x+e*x*y+f*y*y)&7];
   const code=(((b+d)>>1)&1)|((((c+f)>>1)&1)<<1);
   const q=(d>>1)|((e>>2)<<1)|((f>>1)<<2); caps[m][4*q+code]=Math.max(caps[m][4*q+code],v);
  }
 }
 const aff=(a,r)=>((a&1)^(((a>>1&r)&1)^((a>>2&(r>>1))&1)^((a>>3&(r>>2))&1)));
 let max=0,uncoupled=caps.reduce((s,a)=>s+Math.max(...a),0);
 for(let q=0;q<8;q++)for(let a=0;a<16;a++)for(let b=0;b<16;b++){
  let v=0;for(let r=0;r<8;r++)v+=caps[r][4*q+aff(a,r)+2*aff(b,r)];max=Math.max(max,v);
 }
 return [total-uncoupled,total-max];
}

```

## Direct higher-precision feasibility without fitting free roots again

Given proposed local root maps modulo 2^k satisfying [Euler's Newton budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797026212581449), it suffices to evaluate the global weight on their graphs at nonnegative input vectors x of total degree at most floor((k+1)/2) in each parity grid. The unknowns are the ordinary global Newton coefficients, with their stated dyadic steps. These equations are linear congruences in those unknowns. Indeed on a grid the substituted weight belongs to the same Newton class by Euler's composition rule, so every coefficient above that degree vanishes at precision k. The displayed simplex of evaluations determines the remaining Newton coefficients by finite differences, and a weight vanishing there vanishes on the graph identically at that precision. Unique last-coordinate lifting then gives the desired roots. This provides an exact finite acceptance test, rather than requiring independent optimization at each chart.

## Replay

Columns printed per phase are [old independent floor, new coupled floor]. Final output column counts phase/split pairs strictly improved by coupling. All integer counts are below the exact IEEE-754 integer bound.

```js
function bound(n,A,B,C,eps){
 const cf=a=>{const r=[1];for(let i=0;i<a;i++)r.push(Math.round(r[i]*(a-i)/(i+1)));return r};
 const ws=[A,B,C].map(cf);
 let total=0;
 const caps=Array.from({length:8},()=>[0,0,0,0]);
 for(let m=0;m<8;m++){
  const r=m&1,s=m>>1&1,t=m>>2&1;
  const [L,M,R]=ws.map((ar,i)=>ar.filter((_,j)=>(j&1)===(m>>i&1)));
  const h=(eps^(((r+s+t)*(r+s+t-1)/2)&1));const Y=Array(8).fill(0);
  for(let i=0;i<R.length;i++)Y[i&7]=Math.max(Y[i&7],R[i]);
  for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)for(let z=(h^((x+y)&1));z<R.length;z+=2)total+=L[x]*M[y]*R[z];
  for(let a=h;a<8;a+=2)for(let b=1;b<8;b+=2)for(let c=1;c<8;c+=2)
  for(let d=0;d<4;d+=2)for(let e=0;e<8;e+=4)for(let f=0;f<4;f+=2){
   let v=0;for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)v+=L[x]*M[y]*Y[(a+b*x+c*y+d*x*x+e*x*y+f*y*y)&7];
   const code=(((b+d)>>1)&1)|((((c+f)>>1)&1)<<1);
   caps[m][code]=Math.max(caps[m][code],v);
  }
 }
 const aff=(a,r)=>((a&1)^(((a>>1&r)&1)^((a>>2&(r>>1))&1)^((a>>3&(r>>2))&1)));
 let max=0,uncoupled=caps.reduce((s,a)=>s+Math.max(...a),0);
 for(let a=0;a<16;a++)for(let b=0;b<16;b++){
  let v=0;for(let r=0;r<8;r++)v+=caps[r][aff(a,r)+2*aff(b,r)];max=Math.max(max,v);
 }
 return [total-uncoupled,total-max];
}
for(let n=10;n<=30;n+=2){
 let best=[[Infinity,Infinity],[Infinity,Infinity]],improved=0;
 for(let a=1;a<=n;a++)for(let b=a;b<=n-a-b;b++){
  let c=n-a-b;
  for(let e=0;e<2;e++){
   const z=bound(n,a,b,c,e);if(z[1]>z[0])improved++;
   for(let j=0;j<2;j++)best[e][j]=Math.min(best[e][j],z[j]);
  }
 }
 console.log(n, JSON.stringify(best),improved);
}
```
