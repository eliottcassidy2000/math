# A fifth polar deletion adds a ternary coordinate independently of the coplanar quartet

Allow up to five deletions in each of k Brouwer–Haemers factors. Let R count all deleted directions; C count factors whose removed directions contain a whole coplanar four-point section; F count factors with five directions removed. A set of at most five directions contains at most one such section, since two distinct planes intersect in a line and a quadric line contains at most two points. Then:

- The **exact peeling seed number** is 5k+max(1,R+C+F).
- If R>0, the triangle matrix has **2R+2C zero Smith columns**, **5k−R−C+F entries equal to 3** and all other entries 1. If R=0 use 5k+1 entries equal to 3 and all others 1.

Thus five deletions need 11 seeds without the coplanar quartet and 12 with it, versus the four-deletion 9/10 split. No factor need have the same deletion set as another. This concerns the polar test hosts, not the unrestricted Erdős #600 gap.

## The finite geometry locates the two fifth-deletion types

The [four-deletion analysis](https://github.com/eliottcassidy2000/math/blob/c8336eea8d816db0b1d0a4253fb09a3ec66ebef0/research/polar_tensor_four_deleted_directions_mixed_peeling_exact_20261214.md) identifies the direction set with the F9 projective line via rank-one Hermitian matrices. In the bit convention of the replay, the two representatives of the five-deletion sets are masks 31 and 87, with orbits 180 and 72 under PGL(2,9). Mask 31 contains a four-section (its subset 27 is coplanar), and mask 87 does not, checked by containment against the orbit of 27. Those orbit counts add to all 252 five-element sets. The actual F3 coordinates of a direction (x,y,u,z) map to (x+iy)/(z−u) in F9, with i²=−1 (and ∞ when z=u). The check below enumerates the linear fractional group directly.

The Fourier kernel off characteristic three has dimension 2r+2c in one factor: every deleted tangent contributes two modes, and every whole removed nontangent section contributes two. A hyperplane contains one or four quadric points, so this is exhaustive. Modulo 9 the local unit and divided-residual ranks for types 31 and 87 are (69,0) and (70,1). Each sum is already the rational rank, ruling out higher torsion. This gives homogeneous F3 dimensions 12 and 11 respectively. It also shows why a fifth deletion contributes an additional +1 in the ternary dimension beyond the naïve extension of the four-deletion formula.

For the tensor apply the [four-deletion Smith decomposition](https://github.com/eliottcassidy2000/math/blob/58afe614ec2c965ecbcc393e3f83739505421ab5/research/polar_tensor_four_deletion_integral_smith_exact.md): five retained directions still span (a hyperplane contains at most four) and each factor has triangles. A deleted tangent supplies one normalized integral unit-charge word. Across factors there is one scalar charge constraint, a unit pivot when R>0, normalized homogeneous free dimensions 2r_i+2c_i−1 at deleted factors, and normalized torsion counts 5−r_i−c_i+1[r_i=5]. Untouched factors retain five normalized torsion coordinates. This proves the Smith formula. Reduction mod 3 gives the lower bound for local peeling.

## Which anchor must start full?

The canonical masks for types 0,…,7 are 0,1,3,7,15,27,31,87. The first four count deletions, types 4 and 5 are the spanning and coplanar four-deletion types, and 6 and 7 are the two five-deletion types. A subset representative nested inside type 6 is available for every type except 7; type 7 supports types 0,1,2,3,4,7 but cannot support type 5 or 6. Thus:
- If both 6 and 7 occur, start with the 23-site mixed certificate for these two, and keep both anchors;
- If 7 but not 6 occurs, start with the 21-site mixed certificate for types 5 and 7 when 5 is present, otherwise start with the 11-site base of type 7;
- If 6 but not 7 occurs, start with the 12-site base of type 6;
- If neither occurs, the existing four-deletion theorem applies.

Append remaining factors using the appropriate nested mask (or the existing type-5 anchor for additional type-5 factors). In graph labels this can be arranged independently for the new factor by a PGL similitude. Each two-factor diagonal certificate has exactly the target increment and gives each bridge a surviving diagonal neighbor, so the [alternating walk argument](https://github.com/eliottcassidy2000/math/blob/925efef1c4778f633b922d6ac0db941d54d259e8/research/polar_tensor_sharp_peeling_deleted_directions_20261214.md) lifts from a single planted point to a full fiber. This attains the dimension in every pattern.

## Deterministic replay: orbit, two mod-9 ranks, two bases and fifteen pair certificates

```js
function m3(x){return (x%3+3)%3}function add(x,y){return m3(x%3+y%3)+3*m3((x/3|0)+(y/3|0))}function neg(x){return (x%3?3-x%3:0)+3*((x/3|0)?3-(x/3|0):0)}function fmul(x,y){const a=x%3,b=x/3|0,c=y%3,d=y/3|0;return m3(a*c-b*d)+3*m3(a*d+b*c)}function inv(x){for(let y=1;y<9;y++)if(fmul(x,y)===1)return y;throw Error(x)}
const scal=(x,z)=>fmul(x,z), dot=(x,y)=>add(x,neg(y));const P=Array.from({length:10},(_,i)=>i), perms=new Map();for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)for(let d=0;d<9;d++){if(!dot(fmul(a,d),fmul(b,c)))continue;const f=P.map(x=>{let u=x===9?a:add(fmul(a,x),b),v=x===9?c:add(fmul(c,x),d);return !v?9:fmul(u,inv(v));});perms.set(f.join(''),f);}
function orbit(M){return [...new Set([...perms.values()].map(f=>P.reduce((s,i)=>s+((M>>i&1)<<f[i]),0)))];}
function pop(x){let k=0;while(x){x&=x-1;k++}return k;}
const n=81,V=Array.from({length:n},(_,j)=>[1,3,9,27].map(p=>Math.floor(j/p)%3));
const mod=x=>((x%3)+3)%3;
function dr(a,b){const d=V[b].map((v,i)=>mod(v-V[a][i])),f=d.find(x=>x);return d.map(x=>mod(x*f)).join('')}
const normDirs=[...new Set(V.slice(1).flatMap((d,i)=>((d[0]**2+d[1]**2+d[2]**2-d[3]**2)%3===0)?[dr(0,i+1)]:[]))];
function rank3(xs){let n=0,A=xs.map(d=>[...d].map(Number));for(let i=0;i<4;i++){let p=A.findIndex((r,j)=>j>=n&&r[i]);if(p<0)continue;[A[n],A[p]]=[A[p],A[n]];for(let j=n+1;j<A.length;j++){const f=mod(A[j][i]*A[n][i]);A[j]=A[j].map((v,k)=>mod(v-f*A[n][k]));}n++;}return n}
const D3=['1001','0101','0011'], D4=[...D3,normDirs.find(x=>!D3.includes(x)&&rank3([...D3,x])===4)], D5=[...D3,normDirs.find(x=>!D3.includes(x)&&rank3([...D3,x])===3)]; 
function Fp(x){return ((x%3)+3)%3}
function asProj(d){const [x,y,u,z]=[...d].map(Number),b=Fp(z-u);if(!b)return 9;return Fp(x*b)+3*Fp(y*b);}
const masks=[0,1,3,7,15,27,31,87];
function graphM(mask){const omit=normDirs.filter(d=>mask>>asProj(d)&1),T=Array.from({length:n},()=>new Int16Array(n).fill(-1)),adj=V.map(()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let q=V[i].reduce((s,x,k)=>s+(k===3?-1:1)*(x-V[j][k])**2,0);if(q%3||omit.includes(dr(i,j)))continue;
let z=V[i].reduce((z,x,k)=>z+((6-x-V[j][k])%3)*3**k,0);T[i][j]=T[j][i]=z;adj[i].push(j);adj[j].push(i);}return {T,adj};}
const G=Array.from({length:8},(_,i)=>graphM(masks[i]));
function peel(seed,A,B=null){const N=B?n*n:n,seen=new Uint8Array(N),q=[];function put(i){if(!seen[i]){seen[i]=1;q.push(i);}}for(const i of seed)put(i);for(let t=0;t<q.length&&q.length<N;t++){let u=q[t];if(!B){for(const a of A.adj[u])if(seen[a])put(A.T[u][a]);continue;}let x=(u/n)|0,y=u%n;for(const a of A.adj[x])for(const b of B.adj[y])if(seen[a*n+b])put(A.T[x][a]*n+B.T[y][b]);}return q.length;}
function layers(T){const A=[];for(let i=0;i<n;i++)for(const j of T.adj[i]){const z=T.T[i][j];if(i<j&&j<z){const row=new Int8Array(n);row[i]=row[j]=row[z]=1;A.push(row);}}
const reduce=(A,modulus)=>{let k=0;
for(let j=0;j<n;j++){let q=k;while(q<A.length&&A[q][j]%3===0)q++;if(q===A.length)continue;[A[k],A[q]]=[A[q],A[k]];let u=1;while((u*A[k][j])%modulus!==1)u++;for(let l=0;l<n;l++)A[k][l]=(A[k][l]*u)%modulus;
for(let i=k+1;i<A.length;i++){let f=A[i][j];for(let l=0;l<n;l++)A[i][l]=(A[i][l]+modulus*modulus-f*A[k][l])%modulus;}k++;}return k;}
const a=reduce(A,9);const C=A.slice(a).map(row=>row.map(v=>{if(v%3)throw Error(v);return v/3}));const b=reduce(C,3);return {a,b};}
if(perms.size!==720||orbit(31).length!==180||orbit(87).length!==72
 ||orbit(31).includes(87)||!orbit(27).some(x=>(x&31)===x)
 ||orbit(27).some(x=>(x&87)===x)) throw Error('geometry');
if(JSON.stringify([layers(G[6]),layers(G[7])])!==JSON.stringify([{a:69,b:0},{a:70,b:1}]))throw Error('Smith');
const bs={"6":[0,37,45,32,71,24,3,33,40,66,64,61],"7":[0,61,62,40,67,32,80,42,14,39,50]};
const pair={"6,0":[0,[[28,24],[20,1],[43,12],[76,58],[43,45]]],"6,1":[2,[[17,60],[19,46],[38,80],[40,6],[74,24],[4,60]]],"6,2":[6,[[59,56],[15,53],[42,25],[20,13],[31,58],[66,29],[64,68]]],"6,3":[26,[[80,64],[73,12],[38,4],[74,43],[28,52],[77,9],[0,13],[17,4]]],"6,4":[30,[[59,65],[19,29],[50,35],[30,78],[53,32],[59,58],[20,19],[45,14],[53,16]]],"6,5":[27,[[19,40],[14,74],[56,54],[46,54],[70,2],[30,13],[71,46],[76,4],[3,29],[42,52]]],"6,6":[31,[[21,6],[39,77],[73,30],[59,62],[54,13],[46,66],[38,34],[52,40],[2,70],[68,61],[33,49],[2,4]]],"7,0":[0,[[61,41],[22,80],[51,64],[27,80],[36,67]]],"7,1":[2,[[60,43],[64,26],[63,78],[58,29],[67,3],[68,16]]],"7,2":[6,[[36,7],[65,56],[43,19],[65,4],[56,67],[53,65],[79,70]]],"7,3":[7,[[34,80],[31,0],[70,21],[4,64],[47,63],[28,46],[49,71],[57,8]]],"7,4":[71,[[65,14],[38,73],[58,20],[13,15],[71,80],[21,26],[30,14],[20,16],[75,5]]],"7,7":[87,[[1,26],[37,46],[57,72],[20,5],[60,77],[2,24],[67,64],[24,41],[40,49],[20,67],[16,41]]]};
const mix={"6,7":[[52,52],[74,74],[10,10],[5,5],[14,14],[58,58],[56,56],[77,77],[46,46],[59,59],[42,42],[67,67],[21,74],[38,51],[57,3],[76,58],[15,37],[67,40],[74,27],[70,11],[12,65],[67,57],[15,26]],"5,7":[[22,22],[68,68],[10,10],[79,79],[16,16],[34,34],[1,1],[33,33],[76,76],[30,30],[11,11],[34,72],[4,47],[4,65],[61,21],[53,80],[46,68],[53,56],[19,24],[11,20],[46,66]]};
const w=[5,6,7,8,9,10,12,11];
for(const [r,base] of Object.entries(bs))
 if(base.length!==w[r]||peel(base,G[r])!==n)throw Error('base');
for(const [key,[mask,bridge]] of Object.entries(pair)){
 const [r,s]=key.split(',').map(Number),A=G[r],B=graphM(mask);
 if((masks[r]&mask)!==mask||!orbit(masks[s]).includes(mask))throw Error('type');
 if(bridge.length!==w[s]||bridge.some(([i,j])=>i===j||!A.adj[i].some(z=>B.T[j][z]>=0)))throw Error('bridge');
 if(peel([...V.map((_,i)=>i*(n+1)),...bridge.map(([i,j])=>i*n+j)],A,B)!==n*n)throw Error('pair');
}
for(const [key,seed] of Object.entries(mix)){
 const [r,s]=key.split(',').map(Number);
 if(seed.length!==w[r]+w[s]||peel(seed.map(([i,j])=>i*n+j),G[r],G[s])!==n*n)throw Error('mixed');
}
```
