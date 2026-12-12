# One neutral extension-field observer recovers an entire parallel bundle

[Fixed single-port tags](hadamard_parallel_seam_minimal_pendant_calibration_20261212.md) take m−1 marked indices for a bundle of m seams. If we may enlarge the color palette from F_q to F_(q^m), there is a different exact construction: **one marked calibration seam, three additional vertices, m+1 extra readings**, with no changes to any old seam reading except a known factor t³. It recovers the full left marked resolvent and uses the old pair products to recover the right pair weights. This exchanges field degree for independent physical marks; it is not a binary improvement at fixed palette.

## A neutral internal pair

At the left core with resolvent R=(tI−C)^(-1), add two vertices z,z' with zero diagonal, no mutual edge, and identical interior contact columns u. In characteristic two the Schur correction to tI−C is
```
t^(-1)(u u^T + u u^T) = 0.
```
This remains true for the complete old matrix at *every old seam setting*. With the clones isolated from outside modules, the new determinant is t² times the old one and the old resolvent block is unchanged. Put a third vertex in a new isolated leaf module, and make z its only marked seam to the old board. With that seam off the extra factor is t³.

At the completely detached core, the augmented resolvent has
```
Rnew[z,z] = t^(-1) + t^(-2) u^T R u,
Rnew[z,i] = t^(-1) (R u)_i
```
by the block inverse. The old port response R[i,i] is unchanged.

## Read and unpack the coded observer

Choose a constant F_q-basis beta_1,...,beta_m of F_(q^m). Put u_i=beta_i at the left ports, zero elsewhere. All old resolvent entries lie in F_q(t); the squared basis beta_i² is still a basis over F_q and hence over F_q(t) in the rational extension field.

1. Activate just the new calibration seam. Normalizing its coefficient by the all-off reading gives t^(-1)Rnew[z,z], since the other endpoint is isolated. This reads the marked diagonal d_z. In characteristic two, R symmetric gives u^T R u=Σ beta_i² R[i,i]. Extract coefficients in the squared basis from t²d_z+t to recover *all* old port diagonals R[i,i].
2. Activate that seam together with original seam i. The two seams meet at the left module alone. The normalized comparison, after removing the two singleton ratios, gives the local pair weight k_i=(Rnew[z,i])²/(d_z R[i,i]) (add one to the normalized two-port factor). Thus it reads the rational element
```
t² d_z R[i,i] k_i = Σ beta_j² R[i,j]².
```
Extract the m coefficients. No ambiguous square root is needed for the matching calculation. Repeat for i=1,...,m.
3. We now know each left normalized pair factor. The old parallel pair product divides by that nonzero factor (distinct ports give monic complementary determinants), yielding the right factor. The old singleton products and all local factors determine the complete pencil by the local matching formula.

There are m pair activations and one singleton activation beyond the original bank: all old readings, including the baseline and old singletons needed to take mixed differences, merely acquire the known factor t³. At an intermediate palette extension of degree e one can use disjoint groups of at most e encoded port coordinates, and repeat with new observer vectors, reusing the same neutral pair. A single nonzero generic appended contact cannot effect this universal neutral lift: for a diagonal core with freely varying diagonals, the extra characteristic term is Σ u_i² product_(j≠i)(t−d_j). As a polynomial identity in the independent d_j it vanishes only for u=0. The cancellation here comes from a pair, not from a hidden one-vertex self-loop.

This is a finite base-change and descent construction. The old graph remains over the base field, and the copied pair makes the change invisible until the new seam is used. The extension-field coefficients retain precisely the rows needed upon descent; no arithmetic-geometric absolute object is claimed.

## Literal replay

Binary symmetric cores with four marked ports, coded observer over F_16, and a base-field spectral specialization t=1. For 110 nonsingular controls the replay independently recovers 440 rows (1,760 entries) and verifies 1,760 old seam readings are unchanged at that specialization with the observer off. The symbolic Schur identity supplies all t and all seam colors.
```js
const q=16,m=4,mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=19;}return z;};
const M=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>mul(a,b))),I=M.map(row=>row.indexOf(1));
function elim(A,inv=false){
 const n=A.length,B=A.map((r,i)=>r.map((x,j)=>x^+(i===j)).concat(inv?Array.from({length:n},(_,j)=>+(i===j)):[]));let z=1;
 for(let i=0;i<n;i++){
  let j=i;while(j<n&&!B[j][i])j++;if(j===n)return null;
  [B[i],B[j]]=[B[j],B[i]];const p=B[i][i];z=M[z][p];
  if(inv)for(let k=i;k<B[i].length;k++)B[i][k]=M[B[i][k]][I[p]];
  for(let j=inv?0:i+1;j<n;j++)if(j!==i&&B[j][i]){const c=inv?B[j][i]:M[B[j][i]][I[p]];for(let k=i;k<B[j].length;k++)B[j][k]^=M[c][B[i][k]];}
 }
 return inv?B.map(r=>r.slice(n)):z;
}
const u=Array.from({length:m},(_,i)=>1<<i),v=u.map(x=>M[x][x]),decode=new Map;
for(let x=0;x<q;x++)decode.set(v.reduce((s,w,i)=>x>>i&1?s^w:s,0),x);
const n=m+2;let seed=2639;
const rn=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1;};
let boards=0,rows=0,entries=0,neutral=0;
for(let z=0;z<20000;z++){
 const A=Array.from({length:n},()=>Array(n).fill(0)),B=Array.from({length:n},()=>Array(n).fill(0));
 for(const C of [A,B]) {
  if(z<100){for(let i=0;i<n/2;i++)for(let j=0;j<i;j++){const x=rn();for(let u=0;u<2;u++)for(let v=0;v<2;v++)C[2*i+u][2*j+v]=C[2*j+v][2*i+u]=x;}}
  else for(let i=0;i<n;i++)for(let j=0;j<=i;j++)C[i][j]=C[j][i]=rn();
 }
 const R=elim(A,true),S=elim(B,true);if(!R||!S||Array.from({length:m},(_,i)=>i).some(i=>!R[i][i]||!S[i][i]))continue;
 const P=Array.from({length:2*n+3},(_,i)=>Array.from({length:2*n+3},(_,j)=>i<n&&j<n?A[i][j]:i>=n&&i<2*n&&j>=n&&j<2*n?B[i-n][j-n]:0));
 for(let i=0;i<m;i++)for(const k of [2*n,2*n+1])P[i][k]=P[k][i]=u[i];
 const seams=Array.from({length:m},(_,i)=>[i,n+i]).concat([[2*n,2*n+2]]);
 function read(L){for(let i=0;i<seams.length;i++){const [r,c]=seams[i];P[r][c]=P[c][r]=+L.includes(i);}return elim(P)||0;}
 const b=read([]),x=read([m])^b,dz=M[x][I[b]];if(!dz)continue;
 const d=decode.get(dz^1);for(let i=0;i<m;i++)if((d>>i&1)!==R[i][i])throw Error("diagonal");
 for(let i=0;i<m;i++){
  const y=read([i])^b,z=read([i,m])^x^y^b;
  const k=1^M[M[b][z]][I[M[x][y]]],f=decode.get(M[k][dz]);
  for(let j=0;j<m;j++){if((f>>j&1)!==R[i][j])throw Error("matrix row");entries++;}
  rows++;
 }
 for(let mask=0;mask<1<<m;mask++){
  const J=Array.from({length:m},(_,i)=>i).filter(i=>mask>>i&1), old=read(J),Y=P.slice(0,2*n).map(r=>r.slice(0,2*n));
  if(old!==(elim(Y)||0))throw Error("neutrality");neutral++;
 }
 boards++;
}
console.log({boards,rows,entries,neutral});
```
