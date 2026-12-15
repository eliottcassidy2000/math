# Two Petersen deletions cannot both stay connected

Use the [dual deletion dictionary](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md) and [single-seam law](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md). The marked minimal repairs are uniform spanning trees of KG(6,2). For symbol a, X_a counts seam edges; P_a is the Petersen graph on duads avoiding a. For distinct symbols a,b,

    X_b | (X_a=5) = 7 + Bin(4,1/2) + Bin(3,2/5),

with independent terms. Thus keeping one deletion connected forces every other deletion to split into at least three components, since its induced forest has X_b−4 components. Also

    Cov(X_a,X_b) = −94/225.

These are statements about the marked repair ensemble, not unmarked surfaces.

## Conditional two-seam law

When X_a=5, each of the five a-duads is a leaf and P_a carries a uniform Petersen tree. Each leaf independently chooses one of six neighbors. The leaf ab contributes one edge to X_b. The four other a-duads independently choose a b-duad in P_a with probability 3/6. It remains to count Y, the b-cut edges of the uniform Petersen tree.

Inside P_a the four b-duads are independent; their complement is KG(4,2), three disjoint matching edges. Give crossing edges weight x. Eliminating the four b-rows gives a factor (3x)^4 and the six-vertex Schur matrix (1+2x)I−A−(x/3)CᵀC, where A is the matching adjacency and C is incidence between the four b-duads and six complement pairs. Here C has column indexed by the two symbols *avoiding* the complement pair. On the three matching-antisymmetric directions CᵀC acts by 2; on the two zero-sum matching-symmetric directions it acts by 0. Indeed CCᵀ=2I+J, and complementary columns of C sum to the constant vector. Therefore the nonzero Schur eigenvalues are (2+4x/3) three times and 2x twice. The weighted count is 16x⁶(3+2x)³, so Y=6+Bin(3,2/5). The outside choices remain independent of this internal tree.

There is also a deterministic proof of mutual exclusion: if both deletions are connected, every vertex in either deleted star is a leaf. Removing their union would leave a connected tree on the six duads avoiding both symbols, but those induce the three disjoint matching edges. Since each tree edge contributes to exactly four seams, ∑_a X_a=56. Exchangeability and the one-seam variance 94/45 give the covariance. Exactly one Petersen deletion stays connected with probability 6(2/3)^4(2/5)^5=1024/84375.

## Literal F=U+S, with its arithmetic tag still marked

The archived [ten-divisor chart](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md) sends the ten proper divisors of p²qr to edges of K₅ with symbols {0,P,Q,R,∞}. Give these edges Petersen adjacency (disjoint endpoints). The three nonsquarefree divisors are P∞,Q∞,R∞; the seven squarefree labels induce a **subdivided claw**, centered at 0∞=pqr. The three arms are

    pqr — qr — p,    pqr — pr — q,    pqr — pq — r.

More precisely, each prime divisor and its nonsquarefree tag p·lcm(p,ℓ) have a **unique** common Petersen neighbor, the product of the other two prime divisors. Attaching each tag through that particular neighbor gives a canonical marked spanning tree realizing the arithmetic pairing by three disjoint two-step arms through the squarefree composites. It realizes a tagged copy of U; the prime set was already inside S.

In a uniform Petersen tree, the induced squarefree part is connected iff all six claw edges occur. In that event each outside nonsquarefree label independently attaches as a leaf, with three choices. Exactly 27 out of 2,000 Petersen trees have this property. Exactly **one** uses all three arithmetic tags through their prescribed intermediates. This is an explicit incidence bridge, not a claim that the Petersen adjacency preserves multiplication or divisor order. For example p and pq are comparable by divisibility but their three-symbol edge labels share P and are not adjacent.

```js
const edges=(S)=>S.flatMap((a,i)=>S.slice(i+1).map(b=>[a,b]));
const G=edges([0,1,2,3,4,5]);
const adj=(a,b)=>a.every(x=>!b.includes(x));
const det=A=>{A=A.map(row=>row.slice());let s=1n,d=1n,n=A.length;
 for(let i=0;i<n-1;i++){if(!A[i][i]){let j=i+1;while(j<n&&!A[j][i])j++;if(j===n)return 0n;[A[i],A[j]]=[A[j],A[i]];s=-s;}
  const p=A[i][i];
  for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)A[j][k]=(p*A[j][k]-A[j][i]*A[i][k])/d;
  for(let j=i+1;j<n;j++)A[j][i]=0n;d=p;
 }return s*A[n-1][n-1];};
function count(V,w){
 const L=Array.from({length:V.length},()=>Array(V.length).fill(0n));
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(adj(V[i],V[j])){
  const z=w(V[i],V[j]);L[i][i]+=z;L[j][j]+=z;L[i][j]=L[j][i]=-z;
 }
 return det(L.slice(1).map(row=>row.slice(1)));
}
const P=G.filter(a=>!a.includes(0));
for(const x of [1n,2n,3n,5n,7n]){
 const p=count(P,(a,b)=>a.includes(1)!==b.includes(1)?x:1n);
 if(p!==16n*x**6n*(3n+2n*x)**3n)throw Error("Petersen cut");
}
if(count(G,()=>1n)!==3n**9n*5n**8n)throw Error("total");
const prime=[[2,3],[2,4],[2,5]], extra=[[1,3],[1,4],[1,5]];
const S=P.filter(a=>!extra.some(b=>a.toString()===b.toString()));
if(count(S,()=>1n)!==1n)throw Error("squarefree core");
for(let j=0;j<3;j++){
 const as=P.filter(u=>adj(u,prime[j])&&adj(u,extra[j]));
 if(as.length!==1||as[0].toString()!==[3,4,5].filter(x=>x!==j+3).toString())throw Error("tag map");
}
console.log("Five weighted tree counts; three unique divisor-tag paths.");
```

## If the squarefree claw is not forced: exact price of the arithmetic tag

Force just the three shortest prime-to-tag paths, not the three edges from the claw center pqr to the intermediary composites. The forced forest consists of three disjoint two-edge paths plus isolated pqr. Contract each forced path. The resulting four-vertex weighted graph has one edge from pqr to each arm and two edges between any two arms. If pqr edges have weight x, the cofactor on the arms has diagonal (4+x) and off-diagonal −2. Its determinant is x(x+6)².

Thus 49 of the 2,000 Petersen trees **retain all three arithmetic routes**, whereas only one has those routes **and** the connected squarefree claw. Given the routes, the degree of pqr is 1+Bin(2,1/7), and the squarefree claw stays connected with probability 1/49. In contrast, if one permutes the three arithmetic tags, forcing the shortest paths for a transposition leaves 192 trees, and a 3-cycle leaves 392. The mistakes use direct Petersen edges when a prime is matched with the wrong tag, so minimizing graph distance would positively prefer the wrong map. This is a specific lost-mark obstruction, not a comparison of the primes by magnitude.

The following exact contraction checker reuses the functions and constants from the preceding replay. This attachment statistic is separate from the [conditional five-seam joint law](https://github.com/eliottcassidy2000/math/blob/55987ddead55aff5058df26d0203ce1f302a3f11/research/paley-nine-conditional-five-seam-polynomial.md).

```js
function countForced(forced,weight=()=>1n){
 let f=P.map((_,i)=>i), find=i=>f[i]===i?i:find(f[i]);const ed=[];
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(adj(P[i],P[j]))ed.push([i,j]);
 const idx=a=>P.findIndex(b=>b.toString()===a.toString());
 for(const [a,b] of forced){let i=idx(a),j=idx(b);if(!ed.some(([x,y])=>x===Math.min(i,j)&&y===Math.max(i,j)))throw Error("not edge");if(find(i)===find(j))return 0n;f[find(i)]=find(j);}
 const roots=[...new Set(f.map((_,i)=>find(i)))],N=roots.length;
 const L=Array.from({length:N},()=>Array(N).fill(0n));
 for(const [i,j] of ed){let a=roots.indexOf(find(i)),b=roots.indexOf(find(j));if(a===b)continue;const w=weight(P[i],P[j]);L[a][a]+=w;L[b][b]+=w;L[a][b]-=w;L[b][a]-=w;}
 return det(L.slice(1).map(row=>row.slice(1)));
}
const center=[1,2];
for(const pi of [[0,1,2],[1,0,2],[1,2,0]]){
  const D=[];
  for(let j=0;j<3;j++){if(pi[j]===j){const u=[3,4,5].filter(x=>x!==j+3);D.push([prime[j],u],[u,extra[j]]);}
  else D.push([prime[j],extra[pi[j]]]);}
  const c=countForced(D);
  console.log({pi,total:String(c)});
  if(pi[0]===0)for(const x of [1n,2n,3n,4n,5n]){
    const w=(a,b)=>a.toString()===center.toString()||b.toString()===center.toString()?x:1n;
    if(countForced(D,w)!==x*(x+6n)**2n)throw Error("contracted center");
  }
}
```
