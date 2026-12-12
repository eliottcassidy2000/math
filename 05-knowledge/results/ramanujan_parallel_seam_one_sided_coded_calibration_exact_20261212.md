# One-sided coded parallel-seam calibration needs rank m−1 over every even field

[Euler's omitted-port upper bound](https://github.com/eliottcassidy2000/math/commit/f47f196ffd012f765ad3565e4f6cec5561f8aa2f) recovers an isolated m-seam pencil from a one-sided contact bank of rank m−1. The previous physical lower bound for an arbitrary rank-(m−2) code required m>q+1. **For one-sided codes no field-size restriction is needed.** In particular the binary three-port all-ones observer fails, even with every baseline, singleton and pair reading. The witness uses an unobserved core that compensates the old pair products by reciprocals, rather than looking for a missing edge of the hidden plane.

Fix q even, m≥3, and distinct original terminals on both sides. The coded neutral observers all attach to the left old ports. Let U⊂F_q^m be the span of their base-field contact directions, including all coefficient directions of extension-field contacts. If dim U≤m−2 there exist two symmetric zero-diagonal physical boards over F_q whose baseline, singleton and all pair pencils (including observer–observer pairs) agree, while an original triple coefficient differs. This is a fixed one-sided observer theorem. This construction is one-sided. [Cauchy's concurrent diagonal-decoration construction](https://github.com/eliottcassidy2000/math/commit/bd2ef7a135a34096e99c589c836806fe6ff8f32b) gives the stronger lower bound for both sides combined.

## Hide the change on the observed side

Pick independent v,w in U^⊥ and set D=vwᵀ+wvᵀ, a nonzero alternating matrix with DU=0. Use twins per port, with incidence matrix V whose column at each port is the sum of its two coordinate vectors. Thus VᵀV=0. With interaction matrix C, the physical core VC Vᵀ is square-zero and its marked resolvent is

    t^(−1) I + t^(−2) C.

Compare C and C+D on the left. They have identical detached determinants and marked diagonals; their resolvent differences kill each observer contact. The [neutral observer formulas](https://github.com/eliottcassidy2000/math/commit/1c9a9c0668464bfbd1193735d26854c856f227c6) therefore give equality of every observer diagonal and every old-port/observer cross response. They also give equality of observer cross responses with other observers, since the difference bilinear form vanishes on the contacts. All observers can be present together: all their paired Schur corrections cancel.

At edge ij let c=C_ij, d=D_ij and e be a free constant for the first right board. Since the marked diagonal on each side is t^(−1), the two-port normalized minor is the square of 1 plus t times the off-diagonal resolvent. The first right board has root factor 1+e/t. Force the second right board to have root factor

    ((1+c/t)(1+e/t))/(1+(c+d)/t).

This preserves each old pair product; the right marked diagonals and detached determinant will also be preserved by the following construction.

## Physically make the reciprocal without moving the marked diagonals

Write a=c+d. The needed second right off-diagonal response is

    t^(−2)[ (e+d) + d(e+a)/(t+a) ].

The constant term inside brackets is just the direct twin interaction. The simple pole is a small physical Schur realization. Use three copies of a two-vertex block with edge weight a and zero diagonal. In the first block, connect both twins of i by row p=(1,0) and both twins of j by row q'=d(e+a)(1,1). On the second block attach only i with p, and on the third attach only j with q'. Eliminating the three blocks cancels the two diagonal contributions, while

    p (tI−[[0,a],[a,0]])^(−1) (q')ᵀ = d(e+a)/(t+a).

Use such disjoint blocks for each original pair. In the first board put the same blocks but disconnect their couplings to the ports, keeping the right direct interaction e. The reduced twin matrix is tI−VF(t)Vᵀ, where F(t) is the effective alternating interaction matrix over F_q(t). The square of VF(t)Vᵀ is zero, so both determinants equal t^(2m) times the same block determinant, and both marked diagonals remain t^(−1). The marked entry picks up precisely t^(−2)F_ij(t). This is a zero-diagonal physical instance of [Bunimovich–Webb's rational spectral reduction](https://arxiv.org/abs/0909.0053); the copied incidence is what keeps the determinant and diagonals fixed here. With the left equality this proves equality of all calibrated reads through pairs.

## A triple breaks the match

Choose any original triple containing a position where d≠0, and index its three pair positions by j. Write x_j=c_j/t, z_j=d_j/t, b_j=e_j/t, a_j=x_j+z_j, and let A and Z be the sums of a_j and z_j. On three ports the square root of a normalized local factor is 1 plus the sum of its three root weights. Taking the difference of the two normalized triple square roots gives

    Δ = Z(1+Σ b_j) + (1+A) Σ_j z_j(1+b_j)/(1+a_j).

The coefficient of b_j is Z+(1+A)z_j/(1+a_j). If the three d_j are not all equal, at least one coefficient has nonzero leading term (Σ d_i+d_j)/t, even with all c_j zero. Otherwise they are the same nonzero d. Choose c to be 1 on one pair and zero on the others, and take j on a different pair. The coefficient becomes z_j(A+a_j)/(1+a_j)≠0. Thus choosing e_j either zero or one, with the other e's zero, makes Δ nonzero in at least one case. Squaring does not erase it. With the common baseline and singleton factors this is a literal old triple spectral difference.

This closes the one-sided rank gap for every m and q above, including every full-projective-direction plane. It does not replace the earlier two-sided lower bound for m>q+1. For the corresponding two-sided lower bound use Cauchy's independent diagonal-decoration witness linked above; the reciprocal construction here is a different physical mechanism.

## Archive and replay

The [archived toric extra-digit example](https://github.com/eliottcassidy2000/math/commit/3a0f0df2507ec7a21713c2367ad43712a8cf0322) keeps a coarse paired comparison fixed while a mixed higher channel escapes. The transferable step is keeping the two partners' lower products, not separately freezing their responses. Here the objects are marked finite module resolvents; the reciprocal Schur block preserves their old pair products, but a triple multiplies the sums of local weights and detects the mismatch. This is not an analytic absolute-shtuka statement.

The replay makes 7,040 equal determinant comparisons over F₆₄. It checks all seven nonzero rank-one binary contact vectors at m=3, a full-support F₄ example, and a binary width-four two-observer example. There are more evaluation points than the physical determinant degrees, and the old triple splits in every board pair.

```js
const Q=64, mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&64)a^=67}return z};
const M=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>mul(a,b))),iv=M.map(a=>a.indexOf(1));
const beta=Array.from({length:Q-2},(_,i)=>i+2).find(x=>(M[x][x]^x^1)===0);
const F4=[0,1,beta,beta^1],F2=[0,1];
function all(F,m){const q=F.length;return Array.from({length:q**m},(_,i)=>Array.from({length:m},(_,j)=>F[Math.floor(i/(q**j))%q]))}
const dot=(a,b)=>a.reduce((s,x,i)=>s^M[x][b[i]],0);
const zero=n=>Array.from({length:n},()=>new Uint8Array(n));
function det(A,t){
 const C=A.map((r,i)=>{let x=r.slice();x[i]^=t;return x});let z=1;
 for(let i=0;i<C.length;i++){
  let j=i;while(j<C.length&&!C[j][i])j++;if(j===C.length)return 0;
  [C[i],C[j]]=[C[j],C[i]];const x=C[i][i];z=M[z][x];
  for(let k=i+1;k<C.length;k++)if(C[k][i]){const y=M[C[k][i]][iv[x]];for(let l=i+1;l<C.length;l++)C[k][l]^=M[y][C[i][l]]}
 }
 return z;
}
function run(F,m,U){
 const A=all(F,m).filter(v=>v.some(Boolean)&&U.every(u=>!dot(u,v)));
 const a=A[0],b=A.find(v=>F.every(s=>v.some((x,i)=>x!==M[s][a[i]])));
 const D=zero(m);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)D[i][j]=M[a[i]][b[j]]^M[b[i]][a[j]];
 const pairs=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)pairs.push([i,j]);
 const edge=pairs.findIndex(([i,j])=>D[i][j]),[i,j]=pairs[edge],k=Array.from({length:m},(_,l)=>l).find(l=>l!==i&&l!==j);
 const tri=[i,j,k], d=pairs.map(([i,j])=>D[i][j]);
 const C=d.map(()=>0), E=d.map(()=>0);
 if(D[i][j]===D[j][k]&&D[i][j]===D[i][k])C[edge]=1;
 function mixed(t){
  let L0=1,L1=1,R0=1,R1=1;
  pairs.forEach(([i,j],l)=>{
   if(!tri.includes(i)||!tri.includes(j))return;
   const c=C[l],e=E[l],aa=c^d[l];
   L0^=M[c][iv[t]];L1^=M[aa][iv[t]];R0^=M[e][iv[t]];
   R1^=1^M[M[t^c][t^e]][iv[M[t][t^aa]]];
  });
  return M[L0][R0]^M[L1][R1];
 }
 const ts=Array.from({length:Q-1},(_,i)=>i+1).filter(t=>!F.includes(t));
 let pick=ts.find(t=>mixed(t));
 if(!pick)for(let e=0;e<pairs.length&&!pick;e++){
  if(!pairs[e].every(v=>tri.includes(v)))continue;
  E[e]=1;pick=ts.find(t=>mixed(t));if(!pick)E[e]=0;
 }
 if(!pick)throw Error("no rational witness");
 const n=4*m+6*pairs.length+3*U.length, start=4*m+6*pairs.length;
 function board(s){
  const B=zero(n),add=(i,j,w)=>{B[i][j]^=w;B[j][i]^=w};
  const twin=(L,i,j,w)=>{for(let a=0;a<2;a++)for(let b=0;b<2;b++)add(L+2*i+a,L+2*j+b,w)};
  pairs.forEach(([i,j],l)=>{
   const c=C[l],e=E[l],aa=c^d[l],w=M[d[l]][e^aa],o=4*m+6*l;
   twin(0,i,j,c^(s?d[l]:0));twin(2*m,i,j,e^(s?d[l]:0));
   for(let a=0;a<6;a+=2)add(o+a,o+a+1,aa);
   if(s)for(let a=0;a<2;a++){
    add(2*m+2*i+a,o,1);add(2*m+2*i+a,o+2,1);
    for(const b of [0,1,4,5])add(2*m+2*j+a,o+b,w);
   }
  });
  U.forEach((u,l)=>u.forEach((w,i)=>{add(2*i,start+3*l,w);add(2*i,start+3*l+1,w)}));
  return B;
 }
 const L=board(0),R=board(1),marks=Array.from({length:m},(_,i)=>[2*i,2*m+2*i]);
 U.forEach((_,l)=>marks.push([start+3*l,start+3*l+2]));
 function ev(B,S,t){
  for(const k of S){const [a,b]=marks[k];B[a][b]^=1;B[b][a]^=1}
  const x=det(B,t);
  for(const k of S){const [a,b]=marks[k];B[a][b]^=1;B[b][a]^=1}
  return x;
 }
 let checks=0,split=0;
 for(let t=0;t<Q;t++){
  if(ev(L,[],t)!==ev(R,[],t))throw Error("baseline");checks++;
  for(let i=0;i<marks.length;i++){
   if(ev(L,[i],t)!==ev(R,[i],t))throw Error("singleton");checks++;
   for(let j=i+1;j<marks.length;j++){if(ev(L,[i,j],t)!==ev(R,[i,j],t))throw Error("pair");checks++}
  }
  if(ev(L,tri,t)!==ev(R,tri,t))split++;
 }
 if(!split||Q<=n)throw Error("degree or split");
 return {m,q:F.length,n,U,checks,split};
}
console.log([...all(F2,3).slice(1).map(u=>run(F2,3,[u])),
             run(F4,3,[[1,beta,1^beta]]),run(F2,4,[[1,1,1,1],[1,0,1,0]])]);
```
