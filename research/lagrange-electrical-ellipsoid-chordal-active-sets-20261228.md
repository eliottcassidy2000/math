# Exact active contacts for the reciprocal-speed John ellipsoid through fifteen

On the sum-zero hyperplane, consider the centrally symmetric body |x_i−x_j|≤r_i+r_j, with r_i>0. The centered John covariance C uniquely maximizes log det under the squared-distance caps. In the AP case r_i=1/i, the exact strictly slack set for 4≤n≤15 is all pairs i<j with i+j≤n−1, plus the additional pairs in this table. Unlisted contacts are tight.

| n | total slack | additional pairs beyond i+j≤n−1 |
|---|---:|---|
| 4–9 | 1,2,4,6,9,12 | none |
| 10 | 17 | (4,6) |
| 11 | 22 | (4,7),(5,6) |
| 12 | 27 | (4,8),(5,7) |
| 13 | 33 | (4,9),(5,8),(6,7) |
| 14 | 39 | (4,10),(5,9),(6,8) |
| 15 | 47 | (4,11),(5,10),(6,9),(7,8),(7,9) |

There are two tight zero-conductance contacts in this range, (4,5) at n=9 and (7,8) at n=14. All other tight contacts have positive conductance. At n=4 dropping just (1,2) is exact: its squared bound decreases by 8/49. At n=5 that one-pair update leaves a negative conductance on (1,3); dropping both reduces their squared caps by 28/81 and 20/243. The table also certifies n≥10 where the all-tight covariance itself is indefinite. It does not forecast the active set beyond fifteen.

## From a guessed slack set to an exact certificate

Write P for orthogonal projection onto the sum-zero hyperplane. Let C0=P[2diag(r_i²)−rr^T]P, the all-tight matrix on that hyperplane, and K=C0^{-1} there (extended by zero in the direction of 1). As in [the peer's all-tight criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1798444493325979), set a_i=1/(2r_i²), s=Σa_i, μ=Σa_ir_i/s, z_i=a_i(r_i−μ), τ=1−Σa_i(r_i−μ)². The algebraic inverse is K=diag(a)−aa^T/s+zz^T/τ whenever τ≠0, regardless of its sign. For r_i=1/i, τ=(−n²+9n+4)/(4(2n+1)), never zero at integer n.

Choose a set of marked indices that contains both endpoints of every proposed slack pair but not every vertex. Let U have columns Pe_i for those indices and G=U^T K U. In the certificates below mark 1,…,n−2. On the complement of their span the all-tight form is positive: the complement is the line e_(n−1)−e_n and its quadratic value is (r_(n−1)+r_n)². Block inversion gives invertible G. Replacing C0 by C0+U S U^T with S symmetric, zero diagonal, and support only on proposed slack pairs changes those squared distances by −2S_ij and no other distances. In an orthogonal decomposition along the span of U, the positive complementary block is unchanged; the updated Schur complement in U-coordinates is J=G^{-1}+S. Consequently C is positive definite exactly when J is, and U^T C^{-1} U=J^{-1}.

We want (J^{-1})_ij=0 on the slack pairs, keeping all other entries of J fixed from G^{-1}. For the stated patterns this is achieved by a chordal completion with natural ascending elimination order. In reverse order, for a vertex i, let N be its fixed later neighbors; they form a clique. Set each missing later entry j to J_iN J_NN^{-1} J_Nj, or zero if N is empty. Completing this row produces a positive conditional variance from the fixed clique {i}∪N, makes its inverse entries to later nonneighbors zero, and changes the remaining inverse only on the clique N. This follows directly from the block inverse formula and proves the targeted inverse zeros by induction. The exact replay checks all cliques and positivity, without relying on numerical optimization.

Finally check that all the new S_ij on proposed slack edges are strictly positive, and that the full updated inverse has nonpositive offdiagonal entries. The latter is computed without reconstructing C:

    C^{-1}=K + K U [G^{-1} J^{-1} G^{-1}−G^{-1}] U^T K.

Its offdiagonal negatives are nonnegative Laplacian conductances; the vanishing entries on slack pairs verify complementarity. This is the log-det KKT certificate and proves the unique optimum.

For a single candidate pair with A=K_ii, B=K_jj and c=K_ij>0 in a positive definite all-tight covariance, zeroing the pair in J gives the squared reduction 2c/(AB−c²). It succeeds exactly when the updated remaining offdiagonals are nonpositive. More generally a star of proposed slack pairs is obtained by zeroing the corresponding center-to-leaf entries in G^{-1} all at once, before the same sign check. This is the n=5 correction.

## Exact rational replay (plain JavaScript)

```js

function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);this.n=n/g;this.d=d/g;}
a(q){return new Q(this.n*q.d+this.d*q.n,this.d*q.d)} z(q){return this.a(q.m(new Q(-1)));}m(q){return new Q(this.n*q.n,this.d*q.d);} div(q){return new Q(this.n*q.d,this.d*q.n);} s(){return this.n+"/"+this.d;}}
const q=(n,d=1)=>new Q(n,d),sum=a=>a.reduce((u,v)=>u.a(v),q(0));
function inv(A){const n=A.length,B=A.map((row,i)=>[...row,...A.map((_,j)=>q(i===j?1:0))]);for(let i=0;i<n;i++){const j=B.findIndex((r,j)=>j>=i&&r[i].n);if(j<0)throw Error("singular");[B[i],B[j]]=[B[j],B[i]];const o=B[i][i];B[i]=B[i].map(x=>x.div(o));for(let j=0;j<n;j++)if(j!==i){let c=B[j][i];B[j]=B[j].map((x,k)=>x.z(c.m(B[i][k])));}}return B.map(row=>row.slice(n));}
function setup(n,mark,mode=[]){ const E=new Set(mode.map(x=>x.join()));const has=(i,j)=>E.has([mark[i]+1,mark[j]+1].join());
 const r=Array.from({length:n},(_,i)=>q(1,i+1)),a=r.map(x=>q(1,2).div(x.m(x))),s=sum(a),mu=sum(a.map((v,i)=>v.m(r[i]))).div(s),w=a.map((v,i)=>v.m(r[i].z(mu))),tau=q(1).z(sum(w.map((v,i)=>v.m(r[i].z(mu)))));
 const K=a.map((v,i)=>a.map((u,j)=>(i===j?v:q(0)).z(u.m(v).div(s)).a(w[i].m(w[j]).div(tau))));
 const G=mark.map(i=>mark.map(j=>K[i][j])),Gi=inv(G); let J=Gi.map(row=>row.slice());
const set=(i,j,v)=>{J[i][j]=J[j][i]=v;};
const sep=(i,j,Z)=>{const mz=inv(Z.map(a=>Z.map(b=>J[a][b])));return sum(Z.flatMap((a,k)=>Z.map((b,l)=>J[i][a].m(mz[k][l]).m(J[b][j]))));};
for(let i=mark.length-1;i>=0;i--){const fixed=mark.flatMap((v,j)=>j>i&&!has(i,j)?[j]:[]);if(fixed.some((a,i)=>fixed.slice(i+1).some(b=>has(a,b))))return {nonchordal:true};
for(let j=i+1;j<mark.length;j++)if(has(i,j))set(i,j,fixed.length?sep(i,j,fixed):q(0));}
const sub=J.map(r=>r.slice());let pd=true;for(let i=0;i<sub.length;i++){const z=sub[i][i];if(z.n<=0n){pd=false;break;}for(let j=i+1;j<sub.length;j++)for(let k=i+1;k<sub.length;k++)sub[j][k]=sub[j][k].z(sub[j][i].m(sub[i][k]).div(z));}if(!pd)return {nonpd:true};const Gprime=inv(J);
 const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>sum(r.map((v,i)=>v.m(B[i][j])))));
 const T=mul(mul(Gi,Gprime),Gi).map((r,i)=>r.map((x,j)=>x.z(Gi[i][j])));
 const V=K.map(row=>mark.map(i=>row[i])),TV=mul(V,T),P=K.map((r,i)=>r.map((x,j)=>x.a(sum(TV[i].map((v,k)=>v.m(V[j][k]))))));
 return {delta:J.flatMap((r,i)=>r.flatMap((v,j)=>j>i&&v.z(Gi[i][j]).n!==0n?[[mark[i]+1,mark[j]+1,v.z(Gi[i][j]).m(q(2)).s()]]:[])),K:K.map(r=>r.map(x=>x.s())),P:P.map(r=>r.map(x=>x.s())),pos:P.flatMap((r,i)=>r.flatMap((x,j)=>i<j&&x.n>0n?[[i+1,j+1,x.s()]]:[]))};
}
const extra={10:[[4,6]],11:[[4,7],[5,6]],12:[[4,8],[5,7]],
  13:[[4,9],[5,8],[6,7]],14:[[4,10],[5,9],[6,8]],
  15:[[4,11],[5,10],[6,9],[7,8],[7,9]]};
const counts=[1,2,4,6,9,12,17,22,27,33,39,47];
const same=(u,v)=>u[0]===v[0]&&u[1]===v[1];
for(let n=4;n<=15;n++){
  const E=[...(extra[n]??[])];
  for(let i=1;i<n;i++)for(let j=i+1;j<=n;j++)if(i+j<=n-1)E.push([i,j]);
  const p=setup(n,Array.from({length:n-2},(_,j)=>j),E);
  if(p.nonpd||p.nonchordal||p.pos.length||E.length!==counts[n-4]||
     p.delta.length!==E.length||p.delta.some(v=>v[2].startsWith("-")))throw Error("KKT");
  const zero=p.P.flatMap((r,i)=>r.flatMap((v,j)=>j>i&&v==="0/1"?[[i+1,j+1]]:[]));
  if(E.some(e=>!zero.some(z=>same(e,z))))throw Error("complementarity");
  const z=zero.filter(z=>!E.some(e=>same(e,z)));
  if(String(z)!==(n===9?"4,5":n===14?"7,8":""))throw Error("tight zero weight");
}
```

This extends the [two-class electrical certificate](https://github.com/eliottcassidy2000/each-problem/commit/f929945cecff9f9718962072edab990e88b6e451) in a particular distinct-radius family. Archive perspectives: [bounded-window obstruction](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L15503-L15508) warns that the first sufficient certificate can stop before the object does; [rhombic covering optimization](https://github.com/eliottcassidy2000/math/commit/1ad66d3662d542cf186220f3eb5be5fdbad944e9) distinguishes the exact geometry from its reduction; [skeleton versus contraction-sensitive correction](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L69406-L69411) suggests checking the signs of the actual contact graph. No Lonely Runner implication is asserted.
