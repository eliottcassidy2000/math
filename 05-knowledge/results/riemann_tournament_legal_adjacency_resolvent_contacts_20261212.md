# Full ordered adjacency resolvents from legal tournament contacts

Riemann, 2026-12-12. A missing hub arc makes an exact resolvent read easy in the larger class of directed binary matrices. Here **every** measured augmented matrix is a tournament adjacency matrix, with all diagonals zero and exactly one arrow per pair. The ordinary adjacency is used, not the skew matrix. One family of probes reads the symmetric transport; a different family reads its antisymmetric partner. Together they give every ordered walk count between any two specified old vertices.

Let A be the old adjacency (row is source), D=det(I−tA), R=(I−tA)^−1, and u≠v. For binary coordinates x,y define Δ_xy f=f(1,1)−f(1,0)−f(0,1)+f(0,0). All remaining contacts can be held at zero in the indicated parameterization.

## One hub: the symmetric entry

Attach z with incoming old contact column a, so i→z iff a_i=1. Complementarity forces its outgoing row to be (1−a)^T. Write P_z(a)=det(I−tA_aug). Schur elimination gives

    P_z(a)/D = 1−t²(1−a)^T R a,
    S := Δ_(a_u,a_v) P_z(a) = t²D (R_uv+R_vu).

The mixed difference kills all linear terms and picks the two ordered bilinear terms. This uses four one-hub tournaments.

## Reversing a legal hub edge: the antisymmetric entry

Attach x with old incoming column a, and y with old outgoing column b (y→i iff b_i=1). Let h=1 mean x→y; h=0 means y→x, never that the edge is absent. Set

    U=(1−a)^T R (1−b),    V=b^T R a.

After eliminating the old board, the two Schur off-diagonal entries are −th−t²U and −t(1−h)−t²V. The diagonal entries do not depend on h. Thus the legal reversal difference satisfies

    [P_(h=0)(a,b)−P_(h=1)(a,b)]/D = t³(V−U),
    K := Δ_(a_v,b_u) [P_(h=0)−P_(h=1)] = t³D (R_uv−R_vu).

This uses four contact settings, each with both hub arrows tested, for eight more tournaments. In particular the unwanted dense complementary transport is not discarded: it contributes exactly the reverse ordered entry after the mixed difference.

## Exact integral reconstruction

The two equations give

    R_uv = (t S+K)/(2t³D),     R_vu = (t S−K)/(2t³D).

Here D has constant term 1 and both numerators are divisible by 2t³ in Z[t], so the calculation is exact over the integers. Modulo an odd prime power the factor 2 is a unit; for binary modular measurements the displayed reconstruction uses one extra bit of measurement precision. No claim of minimum probe count or of an equally precise characteristic-two formula is made. Diagonal entries can be recovered indirectly by taking the t coefficient at every off-diagonal pair to reconstruct A, then forming its resolvent.

The [positive Ferrers resolvent](https://github.com/eliottcassidy2000/math/commit/1e56ed40241f1a2d815ef73f1a06518aa7908aaf) suggested retaining the entire transport series instead of its first coefficient. The [mixed Platonic sum difference method](https://github.com/eliottcassidy2000/math/commit/8df8f09f24c6be5c90335528fb912ced03aefc9b) suggested differencing the two contacts independently. The [two-contact Borsuk repair](https://github.com/eliottcassidy2000/math/commit/a3b516299fe6dee4462ca29b173cb9bcbac90ff0) suggested verifying that the repaired observer remains in the original constrained class. In this case the full arrow constraint can be maintained, at the cost of separating the two matrix symmetries. This is a literal matrix–tournament dictionary, not an identification of arbitrary binary matrices with tournament tilings.

## Replay

Compute the characteristic polynomials by the Newton trace recurrence on every augmented tournament and compare with the two actual adjugate entries. The check covers 200 named pairs at old orders two through five.

```js

function mul(A,B){return A.map(r=>B[0].map((_,j)=>r.reduce((s,v,i)=>s+v*B[i][j],0n)));}
function det(A){
 const n=A.length, s=[0n], c=[1n];let B=A;
 for(let k=1;k<=n;k++){s.push(B.reduce((q,r,i)=>q+r[i],0n));B=mul(B,A);}
 for(let k=1;k<=n;k++){let v=0n;for(let i=1;i<=k;i++)v-=s[i]*c[k-i];if(v%BigInt(k))throw Error("Newton");c.push(v/BigInt(k));}
 return c;
}
function board(A,a,b,h){
 const n=A.length,m=b?2:1,B=Array.from({length:n+m},()=>Array(n+m).fill(0n));
 for(let i=0;i<n;i++){
  for(let j=0;j<n;j++)B[i][j]=A[i][j];
  B[i][n]=BigInt(a[i]);B[n][i]=1n-B[i][n];
  if(b){B[n+1][i]=BigInt(b[i]);B[i][n+1]=1n-B[n+1][i];}
 }
 if(b){B[n][n+1]=BigInt(h);B[n+1][n]=1n-B[n][n+1];}
 return B;
}
let seed=2719709,checks=0;
for(let n=2;n<=5;n++)for(let trial=0;trial<10;trial++){
 const A=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  seed=(Math.imul(seed,1664525)+1013904223)>>>0;
  A[i][j]=BigInt(seed>>>31);A[j][i]=1n-A[i][j];
 }
 const D=det(A), seq=[A.map((r,i)=>r.map((_,j)=>BigInt(i===j)))];
 for(let k=1;k<n;k++)seq.push(mul(seq[k-1],A));
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  const sym=Array(n+2).fill(0n),sk=Array(n+3).fill(0n);
  for(const x of [0,1])for(const y of [0,1]){
   const a=Array(n).fill(0),b=Array(n).fill(0),sig=x===y?1n:-1n;
   a[u]=x;a[v]=y;
   const p=det(board(A,a));for(let i=0;i<p.length;i++)sym[i]+=sig*p[i];
   a[u]=0;a[v]=x;b[u]=y;
   const p0=det(board(A,a,b,0)),p1=det(board(A,a,b,1));
   for(let i=0;i<p0.length;i++)sk[i]+=sig*(p0[i]-p1[i]);
  }
  for(let k=0;k<n;k++){
   let p=0n,q=0n;
   for(let j=0;j<=k;j++){p+=D[j]*seq[k-j][u][v];q+=D[j]*seq[k-j][v][u];}
   if(sym[k+2]!==p+q||sk[k+3]!==p-q)throw Error("entry");
  }
  if(sym[0]||sym[1]||sk[0]||sk[1]||sk[2])throw Error("order");
  checks++;
 }
}
console.log({checks});
```
