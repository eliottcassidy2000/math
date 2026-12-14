# Integral Smith entries through four polar deletions per factor

Extend the [three-deletion Smith switch](https://github.com/eliottcassidy2000/math/blob/8e88dc177121f692ed89dba8dcadf44a3318842c/research/ramanujan_polar_tensor_smith_deleted_direction_switch.md) to the two four-deletion types. In a k-fold tensor write R for the total deletion count and C for the number of factors whose four removed directions are coplanar. For R>0, the integral triangle matrix has

    2R+2C zero Smith columns,
    5k−R−C entries equal to 3,
    all other entries equal to 1.

At R=0 retain the previous formula (no zero Smith columns and 5k+1 entries equal to 3). In particular the extra seed in a coplanar factor in the [mixed peeling theorem](https://github.com/eliottcassidy2000/math/blob/c8336eea8d816db0b1d0a4253fb09a3ec66ebef0/research/polar_tensor_four_deleted_directions_mixed_peeling_exact_20261214.md) comes with **two** new rational-kernel dimensions and **one fewer** torsion coordinate, not an entry equal to 9.

## Local entries

Over any field of characteristic other than 3, pass to a splitting field for the cubic characters. The same Fourier test as in the three-deletion proof finds 8 nontrivial surviving characters for a spanning four-deletion set and 10 for a coplanar set: the extra two are the nonzero multiples of the functional cutting out that four-point section. Thus the ranks are 73 and 71 in characteristic zero and every non-3 characteristic, ruling out any other primes in the Smith entries. This test and the two orbit representatives are described in the [mixed peeling theorem](https://github.com/eliottcassidy2000/math/blob/c8336eea8d816db0b1d0a4253fb09a3ec66ebef0/research/polar_tensor_four_deleted_directions_mixed_peeling_exact_20261214.md) and the [one-factor classification](https://github.com/eliottcassidy2000/math/blob/8e92235e634e1699811f510965dc50ab272f3d1e/research/hardy_polar_four_deleted_directions_exact_9_or_10_peeling_20261214.md). The unit ranks modulo 3 are 72 and 71; the divided residual ranks from modulo 9 are 1 and 0 respectively, adding up to the full rational ranks. Therefore only the spanning type has a nonunit entry, one 3, and no local 9-entry occurs.

A normalized homogeneous function in a deleted factor has (2r_i+2c_i−1) free coordinates and (5−r_i−c_i) ternary torsion coordinates over Z/3^a, where c_i indicates four coplanar deletions: normalization splits off one free coordinate because differences of levels of a deleted tangent are integer null words and one can arrange a value of one at the normalization point. A nonzero-level indicator, vanishing at that point, makes unit triangle charge. Full factors retain the earlier pure torsion normalization and do not supply a charge parameter over Z/3^a. The integral rectangle decomposition over Z/3^a leaves one scalar equation for the common constant and these charges; the first deleted factor makes it solvable with a unit pivot. With d_0 deleted factors, there is one initial global constant plus d_0 charge coordinates and one equation. Combining the normalized choices gives exactly 2R+2C free dimensions and 5k−R−C ternary coordinates. The same calculation at all other primes uses only free normalized choices and the unit-charge pivot, so no other valuation appears. These are incidence matrices on finite hosts, not an extremal result.

## Local modulo-9 certificate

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

function layers(T){const A=[];for(let i=0;i<n;i++)for(const j of T.adj[i]){const z=T.T[i][j];if(i<j&&j<z){const row=new Int8Array(n);row[i]=row[j]=row[z]=1;A.push(row);}}
const reduce=(A,modulus)=>{let k=0;
for(let j=0;j<n;j++){let q=k;while(q<A.length&&A[q][j]%3===0)q++;if(q===A.length)continue;[A[k],A[q]]=[A[q],A[k]];let u=1;while((u*A[k][j])%modulus!==1)u++;for(let l=0;l<n;l++)A[k][l]=(A[k][l]*u)%modulus;
for(let i=k+1;i<A.length;i++){let f=A[i][j];for(let l=0;l<n;l++)A[i][l]=(A[i][l]+modulus*modulus-f*A[k][l])%modulus;}k++;}return k;}
const a=reduce(A,9);const C=A.slice(a).map(row=>row.map(v=>{if(v%3)throw Error(v);return v/3}));const b=reduce(C,3);return {a,b};}
const out=[layers(G[4]),layers(G[5])];
if(JSON.stringify(out)!==JSON.stringify([{a:72,b:1},{a:71,b:0}]))throw Error(JSON.stringify(out));
```

In the first elimination it is necessary to update **all** coordinates of residual rows, including earlier nonpivot columns whose entries may still be nonzero multiples of three.
