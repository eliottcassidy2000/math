# Sharp polar peeling through four deletions per factor, including mixed types

Extend the [nested-anchor deletion proof](https://github.com/eliottcassidy2000/math/blob/925efef1c4778f633b922d6ac0db941d54d259e8/research/polar_tensor_sharp_peeling_deleted_directions_20261214.md) and the [one-factor four-deletion split](https://github.com/eliottcassidy2000/math/blob/8e92235e634e1699811f510965dc50ab272f3d1e/research/hardy_polar_four_deleted_directions_exact_9_or_10_peeling_20261214.md). In k polar factors, delete r_i≤4 directions from factor i. Put R=Σr_i, and C=the number of factors with four coplanar deletions. The exact peeling seed budget is **5k+max(1,R+C)**. This includes arbitrary tensors containing both coplanar and spanning four-deletion factors.

## Why these two representatives suffice

Identify the quadratic space with the Hermitian two-by-two matrices over F9 via determinant, up to sign: its form is ab−Norm(h), equivalent to the displayed polar form (use a=x3+x2, b=x3−x2 and the norm x0²+x1²). The projective rank-one Hermitian matrices are vv*, one for each extension-field line v∈P¹(F9); the matrix action H↦MHM* by invertible M realizes PGL(2,9) on these directions and is an F3-linear similitude. Move any three selected points to ∞,0,1. A fourth λ is in their F3-linear projective plane exactly when λ∈F3, by the off-diagonal entry of (λ,1)(λ,1)*. The only such choice is 2. The six remaining choices form one orbit under the permutations of ∞,0,1: the anharmonic maps λ↦1−λ and λ↦1/λ generate a group of order six, and the fixed-point equations of its nonidentity elements have no solutions outside F3 (the order-three equation is λ²−λ+1=(λ+1)²). Thus our two test types cover all four-deletion factors, and both representatives contain the same fixed triple.

## The ternary dimension

The [tensor rectangle decomposition](https://github.com/eliottcassidy2000/math/blob/a653d7adf4944f61d4336ae896cc3727d258957e/research/ramanujan_polar_tensor_triangle_integral_smith_exponent_three_20261214.md) of a homogeneous triangle-null word makes it a constant plus one normalized function per factor. The argument applies here: each retained graph is connected, since six retained directions span (no hyperplane contains more than four), and has an odd triangle; hence synchronized walks exist. Each normalized function has constant triangle charge. Full factors cannot have a nonzero charge over F3. In every deleted factor the indicator of a nonzero level of a deleted tangent functional has unit charge on every retained direction, so each deleted factor supplies one free charge parameter. The charges obey a single equation that their sum is zero whenever at least one factor is deleted.

The local homogeneous dimensions are 6 for a full factor and 5+r_i+1[coplanar four] for a deleted factor, from the prior modular calculations. For d_0>0 deleted factors, the dimension is the sum of local dimensions minus k (normalizations), plus one global constant and d_0−1 charge parameters. This is 5k+R+C. With none deleted it is 5k+1. Peeling must determine every ternary null word, giving the lower bound.

## The new mixed start avoids forcing a false diagonal

The two four-deletion types are not nested: their graphs have equal degree but different kernel dimensions. Do not duplicate either type into the other. Instead use the 19-site mixed certificate below, yielding a full G_spanning×G_coplanar as the induction start. Then append a factor of either four-deletion type using its own coordinate as the nested diagonal anchor. Append factors with at most three deletions using either of the four-deletion coordinates (the representatives are nested). In the unmixed cases start with a largest-type one-factor certificate as before.

Every nested pair uses its full diagonal and at most 5+s+1[coplanar four] planted bridges into a factor of type s (s is the deletion count). Each bridge has a usable diagonal neighbor. The [alternate-walk lifting proof](https://github.com/eliottcassidy2000/math/blob/925efef1c4778f633b922d6ac0db941d54d259e8/research/polar_tensor_sharp_peeling_deleted_directions_20261214.md) then fills the entire bridge fiber without extra seeds. The 19-site mixed start is exactly 9+10, and every added factor costs its own weight, giving sharpness.

## Finite certificates

The replay uses canonical integer addresses with low-order trit first. Type 4 is spanning and type 5 denotes four coplanar deletions (not five deletions).

```js
const n=81,V=Array.from({length:n},(_,j)=>[1,3,9,27].map(p=>Math.floor(j/p)%3));
const mod=x=>((x%3)+3)%3;
function dr(a,b){const d=V[b].map((v,i)=>mod(v-V[a][i])),f=d.find(x=>x);return d.map(x=>mod(x*f)).join('')}
const normDirs=[...new Set(V.slice(1).flatMap((d,i)=>((d[0]**2+d[1]**2+d[2]**2-d[3]**2)%3===0)?[dr(0,i+1)]:[]))];
function rank3(xs){let n=0,A=xs.map(d=>[...d].map(Number));for(let i=0;i<4;i++){let p=A.findIndex((r,j)=>j>=n&&r[i]);if(p<0)continue;[A[n],A[p]]=[A[p],A[n]];for(let j=n+1;j<A.length;j++){const f=mod(A[j][i]*A[n][i]);A[j]=A[j].map((v,k)=>mod(v-f*A[n][k]));}n++;}return n}
const D3=['1001','0101','0011'], D4=[...D3,normDirs.find(x=>!D3.includes(x)&&rank3([...D3,x])===4)], D5=[...D3,normDirs.find(x=>!D3.includes(x)&&rank3([...D3,x])===3)]; 
function graph(r){const omit=r===4?D4:r===5?D5:D3.slice(0,r),T=Array.from({length:n},()=>new Int16Array(n).fill(-1)),adj=V.map(()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let q=V[i].reduce((s,x,k)=>s+(k===3?-1:1)*(x-V[j][k])**2,0);if(q%3||omit.includes(dr(i,j)))continue;
let z=V[i].reduce((z,x,k)=>z+((6-x-V[j][k])%3)*3**k,0);T[i][j]=T[j][i]=z;adj[i].push(j);adj[j].push(i);}return {T,adj};}
const G=Array.from({length:6},(_,i)=>graph(i));
function peel(seed,A,B=null){const N=B?n*n:n,seen=new Uint8Array(N),q=[];function put(i){if(!seen[i]){seen[i]=1;q.push(i);}}for(const i of seed)put(i);for(let t=0;t<q.length&&q.length<N;t++){let u=q[t];if(!B){for(const a of A.adj[u])if(seen[a])put(A.T[u][a]);continue;}let x=(u/n)|0,y=u%n;for(const a of A.adj[x])for(const b of B.adj[y])if(seen[a*n+b])put(A.T[x][a]*n+B.T[y][b]);}return q.length;}
const bases={"4":[0,73,35,76,78,67,52,70,3],"5":[0,3,18,14,46,35,54,42,60,55]};
const pairs={"4,0":[[53,7],[50,71],[43,61],[13,37],[80,45]],"4,1":[[73,13],[63,26],[39,24],[52,47],[64,41],[29,76]],"4,2":[[48,42],[59,69],[74,21],[18,60],[52,64],[61,11],[11,69]],"4,3":[[80,65],[21,27],[49,55],[10,58],[29,52],[2,41],[36,25],[76,39]],"4,4":[[62,72],[31,68],[52,42],[79,11],[2,18],[65,26],[39,8],[29,68],[28,5]],"5,0":[[57,9],[29,50],[37,17],[61,62],[56,43]],"5,1":[[13,22],[7,22],[33,20],[4,77],[71,69],[14,78]],"5,2":[[2,23],[33,7],[59,5],[26,63],[76,68],[54,72],[32,28]],"5,3":[[12,43],[52,70],[25,10],[61,23],[30,24],[55,19],[6,25],[54,59]],"5,5":[[14,62],[29,14],[66,61],[65,54],[28,68],[14,69],[21,68],[14,51],[65,40],[11,39]]};
const mix=[[35,35],[67,67],[55,55],[63,63],[9,9],[60,60],[75,75],[4,4],[0,0],[41,41],[35,48],[56,37],[2,46],[6,56],[76,59],[53,49],[61,51],[40,0],[63,76]];
for(const r of [4,5]){
 if(bases[r].length!==5+r||peel(bases[r],G[r])!==n)throw Error('base '+r);
 for(const s of [0,1,2,3,r]){
  const A=G[r],B=G[s],bs=pairs[r+','+s];
  if(bs.length!==5+s)throw Error('length');
  for(const [x,y] of bs)if(x===y||!A.adj[x].some(z=>B.T[y][z]>=0))throw Error('unweldable bridge');
  if(peel([...V.map((_,i)=>i*(n+1)),...bs.map(([i,j])=>i*n+j)],A,B)!==n*n)throw Error('pair');
 }
}
if(mix.length!==19||peel(mix.map(([i,j])=>i*n+j),G[4],G[5])!==n*n)throw Error('mixed');
```

This is a sharp reconstruction statement on specific polar test hosts, not an unrestricted extremal result for Erdős #600.
