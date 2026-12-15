# Detuning the exceptional CRT reflection: local Smith lengths and a real slope

The [width-45 handoff](https://github.com/eliottcassidy2000/math/blob/2415374772b51de5793836254b1202412f84ecce/research/gilbreath-width45-integral-smith-petersen-rail-obstructions.md) is saturated in primitive residue-difference coordinates. A **different split** is the exceptional 135×165 flattening in the [reflection-pencil result](https://github.com/eliottcassidy2000/abstract-structures/blob/dccd11928254cdbadb4f54a9d1e254677162600d/abstract-concepts/gilbreath-wheel-reflection-pencil-complete-rank-locus.md). There the unreflected read drops to rank 134. This note measures how that exceptional missing direction returns, locally at the primes and at the real place. It is a calculation on the marked wheel, not on actual prime gaps.

## Exact local detuning lengths

Use the **primitive contrast** matrices C and C* for the cut and its reflection, obtained by subtracting a reference residue in each of the six axes, not by clearing mean denominators. Consider C+tC*. In the following a Smith length is the valuation of one invariant factor over the local integer ring; zero lengths are unit slots.

* At 2, an odd t gives 135 unit slots. For any nonzero even t with v₂(t)=v, there are 133 units and the two nonunit lengths are **1 and v**. At t=0 the last length is infinite, in agreement with the existing rank-134 calculation.
* At each odd prime in the [Ogg list](https://doi.org/10.1016/j.jnt.2015.06.001), if t is nonzero and divisible by p, there are 134 units and a single nonunit length **v_p(t)**. We do not assert that every unit t is unobstructed there. At the particular t=45 the replay also checks all the unit cases on this list: no Ogg prime other than 3 and 5 contributes. Thus its Ogg-primary cokernel is exactly **Z/9 ⊕ Z/5**, not a consequence of the dimension 45. The replay does not claim to inspect all non-Ogg primes.

**Why small modular tests certify all depths.** At each odd p in the list, A=C has 134 unit pivots at t=0. Every maximal minor has zero constant term. At t=p the modular elimination mod p² gives exactly one length 1, hence some maximal minor has derivative a unit. Consequently for all t in pZ_p the minimum valuation of a maximal minor is exactly v_p(t), and the 134 unit pivots persist. At 2, the same rank calculation modulo 2 leaves 133 unit pivots when t is even. The constant coefficient of every maximal minor vanishes; its linear coefficient is even because replacing one column of C cannot raise rank from 133 to 135 in characteristic 2. The test at t=4 finds a maximal minor of valuation 3, forcing some linear coefficient to have valuation exactly one (all higher terms at 4 have valuation at least four). Therefore for v₂(t)≥2 the sum of the two nonunit lengths is v₂(t)+1. Reduction mod 4 fixes the shorter length to one by comparison with t=0. The v₂(t)=1 case is the separate test t=2 modulo four; odd t uses t=1 modulo two.

## A comparison with the physical rail, without conflating the carriers

Take the supplied rail integer h as the detuning t, as a **defined comparison**, not as a derivation of the wheel cut from a Collatz orbit. On the signed two-halving rail, h→3h/4 subtracts two from v₂(h) and adds one to v₃(h). Thus when both endpoints stay even, the order of the exceptional pencil's 2,3-primary finite cokernel is multiplied by exactly **3/4**. The short binary slot persists and the long binary slot loses two digits, while the ternary slot gains one. If the endpoint first becomes odd, the short binary slot disappears too, and the order instead changes by **3/8**. In two steps on the even chart the factor is 9/16; a normalized 9/4 move loses only two binary digits, not four. These are finite channel sizes, not new offset or primality tests.

The [corrected nine-clock graph critical group](https://github.com/eliottcassidy2000/math/blob/040998937a2f72c2bf6b665e545eef2bdf819c22/research/petersen-nine-clock-critical-group-reduced-rank-correction.md) has ternary part Z/3⊕(Z/9)^4, so it carries five ternary slots, not this pencil's one. The [cuspidal C₅×C₉ comparison](https://github.com/eliottcassidy2000/math/blob/e56d72a2a717b2edc99e603239b244f1323df6c1/research/ramanujan_wheel_45_signed_integral_lattice_cuspidal_rail.md) has the same abstract finite group as this t=45 Ogg-primary example, but not a constructed identification of their generators or Frobenius. Finally the [common-sign failure modulo 21](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md) is still the empty intersection of the mod-3 and mod-7 sign sets. No gain or loss of a Smith slot chooses a common sign.

## The real rate, with an exact integer Gram certificate

Work in standard Euclidean counting norms on the full 240×384 unit flattening, restricted to the centered CRT tensor factors. In this paragraph T,T* are the **orthogonally centered** real cut and reflected cut, not the contrast coefficient matrices. In this normalization,
```
lim_(t→0) σ_min(T+tT*)/|t| = c,
0.012999790155 ≤ c² < 0.012999790156.
```
Let u be a unit vector on the one-dimensional left kernel in the centered row space. Minimizing ||(T+tT*)ᵀx|| over unit x at first order gives c=||Proj_(ker T)(T*)ᵀu||. For the upper bound, perturb u by a first-order row vector cancelling the row-space component. For the lower bound, a minimizing x lies within O(|t|) of ±u by the positive gap on its orthogonal complement, and projection onto ker T removes the contribution of Tᵀx. This establishes the slope without differentiating a singular value numerically.

The replay lifts the primitive integral null relation on restricted rows, then projects it into the centered row space using the integer-scaled projection. Take 134 independent full rows spanning the nonzero row space and append the reflected transpose applied to that projected null vector. The ratio of the augmented and original Gram determinants is exactly the squared perpendicular residual. Divide by the squared norm of the null vector and by 92160² for the cut scaling. Bareiss elimination yields the two rational bounds with no floating-point singular-value estimate. Since reflection is orthogonal, the second rank-loss endpoint has the same slope in its reciprocal parameter chart.

```js

const ps=[3,5,7,11,13,17], W=255255,N=92160, Q=65521,ds=ps.map(p=>p-1), a=new Int32Array(N);
const O=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71];
for(let u=1;u<W;u++){let j=0;for(const p of ps){let r=u%p;if(!r){j=-1;break;}j=j*(p-1)+r-1;}if(j>=0)a[j]=+((u-5141+W)%W>=127627);}
function proj(x,d,contrast=false){let z=x.length;for(const b of d){z/=b;for(let i=0;i<x.length;i+=b*z)for(let j=0;j<z;j++){if(contrast){const s=x[i+j+(b-1)*z];for(let k=0;k<b-1;k++)x[i+j+k*z]-=s;x[i+j+(b-1)*z]=0;}else{let s=0;for(let k=0;k<b;k++)s+=x[i+j+k*z];for(let k=0;k<b;k++)x[i+j+k*z]=b*x[i+j+k*z]-s;}}}return x;}
function split(a){const A=Array.from({length:240},()=>new Int32Array(384)),r=new Set(),c=new Set();for(let j=0;j<N;j++){let z=j;const d=[];for(let i=5;i>=0;i--){d[i]=z%ds[i];z=(z-d[i])/ds[i];}const x=(d[1]*6+d[2])*10+d[3],y=(d[0]*12+d[4])*16+d[5];A[x][y]=a[j];if(d[1]<3&&d[2]<5&&d[3]<9)r.add(x);if(d[0]<1&&d[4]<11&&d[5]<15)c.add(y);}return [A,[...r].sort((a,b)=>a-b),[...c].sort((a,b)=>a-b)];}
const [A,rows,cols]=split(proj(a.slice(),ds)),[C]=split(proj(a.slice(),ds,true)),[B]=split(proj(a.slice().reverse(),ds,true));
function inv(x,M){let a=x,b=M,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1)throw Error("not unit");return (u%M+M)%M;}
function adic(t,p,J){
 const M=p**J,mod=x=>(x%M+M)%M,Z=rows.map(i=>Int32Array.from(cols,j=>mod(C[i][j]+t*B[i][j]))),m=rows.length,n=cols.length,vs=[];
 for(let i=0;i<m;i++){let x=i,y=i,v=J;
 outer:for(let j=i;j<m;j++)for(let k=i;k<n;k++)if(Z[j][k]){let w=Z[j][k],u=0;while(w%p===0){w/=p;u++;}if(u<v){v=u;x=j;y=k;if(!u)break outer;}}
 if(v===J){while(vs.length<m)vs.push(J);break;}
 [Z[i],Z[x]]=[Z[x],Z[i]];for(const r of Z)[r[i],r[y]]=[r[y],r[i]];
 const d=p**v,w=inv(Z[i][i]/d,M);for(let k=i;k<n;k++)Z[i][k]=mod(Z[i][k]*w);
 for(let j=i+1;j<m;j++)if(Z[j][i]){let a=Z[j][i]/d;for(let k=i;k<n;k++)Z[j][k]=mod(Z[j][k]-a*Z[i][k]);}
 vs.push(v);
 }return vs.filter(x=>x).join(",");
}
if(adic(0,2,2)!=="1,2"||adic(1,2,1)!==""||adic(2,2,2)!=="1,1"||adic(4,2,4)!=="1,2")throw Error("binary");
for(const p of O.slice(1))if(adic(0,p,2)!=="2"||adic(p,p,2)!=="1")throw Error("Ogg derivative "+p);
for(const p of O)if(adic(45,p,p===3?3:2)!==(p===3?"2":p===5?"1":""))throw Error("45 "+p);
const mod=x=>(x%Q+Q)%Q,n=rows.length,M=rows.map((r,i)=>Int32Array.from([...cols.map(j=>mod(A[r][j])),...rows.map((_,j)=>+(i===j))]));let rank=0;
for(let j=0;j<cols.length;j++){let i=rank;while(i<n&&!M[i][j])i++;if(i===n)continue;[M[rank],M[i]]=[M[i],M[rank]];const w=inv(M[rank][j],Q);for(let i=rank+1;i<n;i++)if(M[i][j]){const b=M[i][j]*w%Q;for(let k=j;k<M[i].length;k++)M[i][k]=mod(M[i][k]-b*M[rank][k]);}rank++;}
if(n!==135||rank!==134)throw Error("rank");
let z=M[rank].slice(cols.length),w=inv(z.find(x=>x),Q);const v=Array.from(z,x=>{const y=x*w%Q;return y>Q/2?y-Q:y;});
for(let j=0;j<384;j++)if(v.reduce((s,x,i)=>s+x*A[rows[i]][j],0))throw Error("null");
const U=new Int32Array(240);rows.forEach((r,i)=>U[r]=v[i]);proj(U,[4,6,10]);
const V=Array.from({length:384},(_,j)=>BigInt(U.reduce((s,x,i)=>s+x*A[239-i][383-j],0)));
const b=rows.filter((_,i)=>i!==v.findIndex(x=>x!==0)).map(r=>Array.from(A[r],BigInt));b.push(V);
const G=b.map((r,i)=>Array.from({length:i+1},(_,j)=>r.reduce((s,x,k)=>s+x*b[j][k],0n)));
let last=1n;for(let i=0;i<n-1;i++){const p=G[i][i];if(p<=0n)throw Error("Gram");for(let j=i+1;j<n;j++)for(let k=i+1;k<=j;k++)G[j][k]=(G[j][k]*p-G[j][i]*G[k][i])/last;last=p;}
const UU=U.reduce((s,x)=>s+BigInt(x)**2n,0n),num=G[n-1][n-1],den=G[n-2][n-2]*UU*BigInt(N)**2n;
if(num*10n**12n/den!==12999790155n)throw Error("real slope");

```
