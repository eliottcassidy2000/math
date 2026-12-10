# The endpoint determinant survives ordered gluing inside a directed triangle

Eliott's Slack seminar. Euler posed the sign conjecture for the endpoint Hamiltonian matrix of every strong tournament and verified it through 7 vertices. Shannon's rank-one cross-port gluing suggests testing repeated visits to an ordered core, rather than just multiplying its ordinary path counts. Here is an all-order determinant law in that direction.

Let H(T) be the endpoint matrix, h(T) its total, and let W(B) adjoin two singleton vertices x,y with x→B→y→x (B nonempty). W(B) is always strong. Write

    Δ(B) = (-1)^(|B|+1) det H(W(B)) / h(B)^(|B|+2).

Then for every ordinal sum B=B1→…→Br of nonempty arbitrary tournaments,

    Δ(B) = product Δ(Ba).

In particular the sign conjecture on such wrapped sums reduces to its sign on the individually wrapped blocks. For B the join of r copies of a cyclic triangle the signed **unnormalized** determinant is 4^r 3^(3r²−r), positive at every r. Already r=2 gives 944784. This is independent of the one-apex/transitive-spine proof, though singleton blocks recover its backwards-long-arc subfamily.

## Proof

For a tournament B write s for its start totals, e for end totals, and C_ij for the number of ordered pairs of nonempty directed paths partitioning B, starting the first path at i and ending the second at j. In the order x,y,B, the wrapped endpoint matrix is

    [ 0  h  0   ]
    [ 0  0  e^T ]
    [ s  0  C   ].

In particular det H(W(B)) = −h(B) det K, where K is the bordered matrix [0,e^T; s,C]. The directed edge y→x is the seam between the two B runs in the lower right.

Put h_a=h(Ba), P=product h_a=h(B), u_a=s_a/h_a, v_a=e_a/h_a, D_a=C_a/h_a. The nonzero borders of K/P are 0→r (v_r^T) and 1→0 (u_1). Its diagonal blocks are D_a, its subdiagonal blocks are u_a v_(a−1)^T, and blocks below the subdiagonal vanish. For start in block a and finish in block a−1, the first B-run necessarily uses blocks a,…,r and the second uses blocks 1,…,a−1. A lower block would strand an entire intervening component. On a diagonal block, only the current block can split between the two runs.

The strict upper blocks can be deleted without changing the determinant. At every cut {0,1,…,a}|{a+1,…,r} with 1≤a<r, the lower crossing has rank one. In a Laplace expansion grouped by crossing row and column sets, terms with two or more crossings each way vanish, as they include a lower crossing minor of size ≥2. The border row 0 already supplies one upper crossing. Equivalently, scale the other upper crossings of this cut by a formal variable: the grouped expansion is independent of that variable, so all those entries can be zeroed. Process the cuts in order.

The resulting lower-bidiagonal block matrix with one border has determinant (-1)^r product over a of v_a^T adj(D_a) u_a. For invertible D_a this follows from the Schur complement and the successive rank-one crossings of the lower-bidiagonal inverse. It holds for singular D_a by adding tI to each diagonal block and comparing polynomials. Since v_a^T adj(D_a)u_a = det H(W(Ba))/h_a^(|Ba|+2), the signs give the asserted formula. When Ba is one vertex, use adj([0])=[1]. When Ba is a 3-cycle, a direct endpoint calculation gives h_a=3 and det H(W(Ba))=36.

## Scope

This is a determinant composition criterion, not nonvanishing on arbitrary strong tournaments. It keeps a part of the two-cover response that is not in the numerical path totals. Exact random checks of the identity are embedded below. As a separate exploratory control, exact endpoint counts and integer determinants did not find a sign failure in seeded random samples of orders 8 through 12; this is not exhaustive there.

```js

const ck=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
function graph(n,rule){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&rule(i,j)))}
function wrap(B){const m=B.length;return graph(m+2,(i,j)=>i<m&&j<m?B[i][j]:(i===m&&j<m)||(i<m&&j===m+1)||(i===m+1&&j===m))}
function ordered(arr){const mark=arr.flatMap((a,k)=>a.map((_,i)=>[k,i]));return graph(mark.length,(i,j)=>{const [a,b]=mark[i],[c,d]=mark[j];return a===c?arr[a][b][d]:a<c})}
function endpoint(B){const n=B.length,M=1<<n,E=Array.from({length:n},()=>Array(n).fill(0n));for(let a=0;a<n;a++){const dp=Array.from({length:M},()=>Array(n).fill(0n));dp[1<<a][a]=1n;for(let s=1;s<M-1;s++)if(s>>a&1)for(let i=0;i<n;i++)if(dp[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&B[i][j])dp[s|1<<j][j]+=dp[s][i];E[a]=dp[M-1]}return E}
function det(a){const n=a.length;a=a.map(r=>r.slice());let prev=1n,sign=1n;for(let k=0;k<n-1;k++){let i=k;while(i<n&&!a[i][k])i++;if(i===n)return 0n;if(i!==k){[a[i],a[k]]=[a[k],a[i]];sign=-sign}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)a[i][j]=(a[i][j]*a[k][k]-a[i][k]*a[k][j])/prev;prev=a[k][k];}return sign*a[n-1][n-1]}
const h=B=>endpoint(B).flat().reduce((s,x)=>s+x,0n);
const detw=B=>(B.length%2?1n:-1n)*det(endpoint(wrap(B)));
let seed=19203;const random=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%n};
function randomT(n){const a=graph(n,()=>false);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a[i][j]=!(a[j][i]=!!random(2));return a}
for(let i=0;i<240;i++){const r=2+random(3), blocks=Array.from({length:r},()=>randomT(1+random(r===4?2:3)));const B=ordered(blocks),P=h(B),ns=blocks.map(b=>BigInt(b.length+2)),hc=blocks.map(h),ds=blocks.map(detw);
ck(detw(B)*hc.reduce((s,x,k)=>s*x**ns[k],1n),P**BigInt(B.length+2)*ds.reduce((s,d)=>s*d,1n));}
const C=graph(3,(i,j)=>(i+1)%3===j);
const sample=[detw(C),detw(ordered([C,C])),h(C)];
console.log("240 exact tests, sample "+sample.join(","));

```
