# One public vertex preserves full pentagon communication rate on strong tournaments

**Proved** for k>=9 pentagon blocks, on 5k+1 vertices. This answers the collaborators' public strong-closure question, extending their four-vertex cyclic closure and the full rank obtained by entrywise squaring the pentagon count matrix. It is independent of the psychological claims in conversation exchange 2 (lines 129–221, personally read): the common structural diagnostic is to preserve a marked interaction between two shores, rather than infer a global response from one scalar margin. No psychological or Chan–Pak conclusion is asserted.

## 1. The one-vertex strong closure and its exact total H

Let A be an ordinal sum of k labeled five-vertex blocks B_1,...,B_k, all interblock arcs public and forward. Each block's private arcs are partitioned into a pentagon and its complementary pentagram (Alice/Bob). Add a *single* public vertex x, with x -> B_1 and B_i -> x for all i>=2. For k>=2 the tournament is strong: the first block points to every later block, the later blocks point to x, and x points to the first block. These routes connect even two vertices of the same block. No extra public vertex is smaller for this ordinal-block construction, because A itself is not strong.

For a tournament T let H(T) be Hamilton count and G(T) the number of ordered two-path covers allowing an empty path. Equivalently
    G(T)=sum_(S subset V) H(T[S]) H(T[V\S]), H(empty)=1.
For ordinal sums these two quantities each multiply: the two paths have independent named local subpaths in each block, including empty ones, and concatenate uniquely across forward arcs. Let E=B_1 and L=B_2 -> ... -> B_k. An x-first or x-last path contributes H(E)H(L) each. If x is internal, its predecessor must lie in L and successor in E. An ordered pair of paths before and after x is obtained by splitting each shore into two directed paths, requiring nonempty E after x and nonempty L before x. These remove H(E) and H(L) respectively from their G counts. Thus the exact full Hamilton count is
    H_strong = 2 H(E)H(L) + (G(E)−H(E))(G(L)−H(L))
             = (3H(E)−G(E)) H(L) + (G(E)−H(E)) G(L).
There is no appeal to reversal-fixed counts or to an assumed module parity identity. Forty deterministic two-block instances were independently checked against subset DP on all eleven vertices, with zero discrepancies.

## 2. The finite-field spectral certificate

Use masks 0..31, Alice's ordered edges 01,04,12,23,34 and Bob's 02,03,13,14,24; bit 1 means the larger endpoint wins. Write H,G for the corresponding 32×32 local matrices. All operations below are over F7 unless indicated, powers on entries are Hadamard powers. Denote
    D=H∘H,  U=H∘G, V=G∘G,
    a=3H−G, b=G−H.
Exact finite arithmetic gives
    rank D=32; rank V=28; rank(a∘a)=31.
More importantly, L_0=D^-1 U has characteristic polynomial
    (z+1)^4 (z+3)^2 (z+5)^2 (z+6)^4
    (z²+3z+5)^4 (z²+5z+3)^4 (z²+5z+5)(z²+6z+3).
The four quadratics have discriminants 3,6,5,3, all nonsquares mod7. Thus every eigenvalue over an algebraic closure has algebraic multiplicity at most four. The characteristic polynomial and rank checks are reproduced by exact integer code below, not by floating-point factorization.

## 3. Rank of the single-vertex lift

The entrywise square of the full communication matrix is
    (a∘a) ⊗ D^(⊗(k−1))
    + 2(a∘b) ⊗ U^(⊗(k−1))
    + (b∘b) ⊗ V^(⊗(k−1)).
Choose a nonsingular 31×31 minor of a∘a, restricting only the first block's row and column indices. Multiply on the left by its inverse and by D^-1 on every other block. The first two transformed terms become
    I + 2 L_E ⊗ L_0^(⊗(k−1)),
where L_E is a 31×31 matrix with no spectral constraint needed. Over an algebraic closure triangularize both matrices: tensor eigenvalues are products with algebraic multiplicities. For any fixed eigenvalue of L_E and choices of k−2 of the L_0 eigenvalues (counted with multiplicity), a zero of 1+2 times their product imposes at most one value of the last eigenvalue. It has multiplicity <=4, and zeros of a preceding factor cannot give a zero here. Thus at most 31*32^(k−2)*4 diagonal entries vanish. Geometric nullity is no greater than this, so rank of the first two terms is at least (7/8)31*32^(k−1).

The final transformed term has rank at most 31*28^(k−1). By rank subadditivity (applied to the difference), the full squared matrix has rank at least
    31*32^(k−1) (7/8 − (7/8)^(k−1)).
For k>=9 this is strictly larger than 2^(5k−1), since (31/32)(7/8 − (7/8)^8)>1/2. The restriction can only decrease the actual rank. No assumptions about joint eigenvectors of the other terms or diagonalizability are used.

An exact deterministic two-party protocol with c communicated bits and one output party partitions the matrix into at most 2^c transcript rectangles. On each such rectangle the output depends only on that party's own input, hence the piece contributes rank at most one after output squaring and reduction mod7. So c>=ceil(log2 rank)> floor(log2(2^(5k−1)))=5k−1. Sending Alice's whole 5k-bit mask attains 5k bits. For simultaneous exact messages to a referee the rank also implies more than 2^(5k−1) distinct rows and columns, requiring 5k bits each; sending both attains 10k. Therefore **exactly 5k interactive bits and 10k simultaneous bits on strongly connected 5k+1 vertex boards, k>=9**. Small k may satisfy it too; not claimed here. One public vertex is the minimum possible positive closure overhead within the ordinal-block construction.

For comparison the simpler two-vertex cyclic closure A->b->c->A has H_strong=H(A)+G(A). Its squared matrix is D^⊗k+2U^⊗k+V^⊗k. Same argument gives rank >=(7/8)32^k−28^k>2^(5k−1) for k>=8. This independently reduces the earlier four-vertex overhead even at k=8.

## 4. Exact standalone spectral replay (JavaScript)

```js
const n=32,p=7,mod=x=>((x%p)+p)%p;
const E=[[0,1],[0,4],[1,2],[2,3],[3,4]],F=[[0,2],[0,3],[1,3],[1,4],[2,4]];
const H=[],G=[];
for(let a=0;a<32;a++){H[a]=[];G[a]=[];for(let b=0;b<32;b++){
 const arc=(u,v)=>{
  if(u===v)return false;
  const x=Math.min(u,v),y=Math.max(u,v),k=E.findIndex(([s,t])=>s===x&&t===y);
  const bit=k>=0?(a>>k&1):(b>>F.findIndex(([s,t])=>s===x&&t===y)&1);
  return (u<v)!==!!bit;
 };
 let dp=Array.from({length:32},()=>Array(5).fill(0));
 for(let i=0;i<5;i++)dp[1<<i][i]=1;
 for(let s=1;s<32;s++)for(let i=0;i<5;i++)if(dp[s][i])
  for(let j=0;j<5;j++)if(!(s>>j&1)&&arc(i,j))dp[s|1<<j][j]+=dp[s][i];
 let h=dp.map((r,i)=>i===0?1:r.reduce((x,y)=>x+y,0));
 H[a][b]=h[31];G[a][b]=h.reduce((v,x,i)=>v+x*h[31^i],0);
}}
function inv(x){for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error("zero inverse");}
function rank(M){let A=M.map(r=>r.map(mod)),r=0;for(let j=0;j<A[0].length&&r<A.length;j++){
 let i=A.findIndex((x,k)=>k>=r&&x[j]);if(i<0)continue;[A[i],A[r]]=[A[r],A[i]];
 let q=inv(A[r][j]);A[r]=A[r].map(x=>mod(x*q));
 for(let k=r+1;k<A.length;k++)if(A[k][j]){let t=A[k][j];A[k]=A[k].map((x,l)=>mod(x-t*A[r][l]));}r++;
}return r;}
function inverse(A){A=A.map((r,i)=>r.map(mod).concat(Array.from({length:n},(_,j)=>+(i===j))));
 for(let j=0;j<n;j++){let i=A.findIndex((r,k)=>k>=j&&r[j]);if(i<0)throw Error("sing");[A[i],A[j]]=[A[j],A[i]];
 let q=inv(A[j][j]);A[j]=A[j].map(x=>mod(x*q));for(let k=0;k<n;k++)if(k!==j){let v=A[k][j];A[k]=A[k].map((x,l)=>mod(x-v*A[j][l]));}}
 return A.map(r=>r.slice(n));}
function mul(A,B){return A.map(r=>Array.from({length:n},(_,j)=>mod(r.reduce((t,x,k)=>t+x*B[k][j],0))));}
function char(A){A=A.map(r=>r.slice());
 for(let j=0;j<n-2;j++){let i=A.findIndex((r,k)=>k>j&&r[j]!==0);if(i<0)continue;
 [A[i],A[j+1]]=[A[j+1],A[i]];for(let k=0;k<n;k++)[A[k][i],A[k][j+1]]=[A[k][j+1],A[k][i]];
 for(let k=j+2;k<n;k++){let q=mod(A[k][j]*inv(A[j+1][j]));if(!q)continue;
 for(let l=0;l<n;l++)A[k][l]=mod(A[k][l]-q*A[j+1][l]);
 for(let l=0;l<n;l++)A[l][j+1]=mod(A[l][j+1]+q*A[l][k]);}}
 // A is now upper Hessenberg by similarity. Expand leading principal char determinants.
 let P=[[1]];for(let i=0;i<n;i++){let f=Array(i+2).fill(0);
 P[i].forEach((v,j)=>{f[j]=mod(f[j]-A[i][i]*v);f[j+1]=mod(f[j+1]+v);});
 let t=1;for(let j=i-1;j>=0;j--){t=mod(t*A[j+1][j]);let q=mod(t*A[j][i]);P[j].forEach((v,k)=>f[k]=mod(f[k]-v*q));}P.push(f);}
 return P[n];
}
const had=(A,B)=>A.map((r,i)=>r.map((x,j)=>x*B[i][j]));
let D=had(H,H),U=had(H,G),V=had(G,G),a=H.map((r,i)=>r.map((x,j)=>3*x-G[i][j]));
console.log(rank(D),rank(V),rank(had(a,a))); // 32 28 31
let C=char(mul(inverse(D),U));
function pmul(a,b){let c=Array(a.length+b.length-1).fill(0);
 a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y)));return c;}
let fact=[[ [1,1],4],[[3,1],2],[[5,1],2],[[6,1],4],[[5,3,1],4],[[3,5,1],4],[[5,5,1],1],[[3,6,1],1]],f=[1];
for(let [b,k] of fact)for(let i=0;i<k;i++)f=pmul(f,b);
if(C.join()!==f.join())throw Error("characteristic factorization");console.log(C);
```

## 5. Typed bridges

- [Marked threshold communication rank product](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-chan-pak-threshold-communication-rank-product.md) keeps vector outputs; here the full single count is squared and a bounded spectral multiplicity survives the nonproduct closure.
- [Strong-tournament communication gate](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-chan-pak-strong-tournament-communication-and-tate.md) treats a modular predicate; the new construction measures exact H.
- [Four-party path gate](https://github.com/eliottcassidy2000/math/blob/main/research/chan-pak-four-party-six-vertex-intersection-gate-and-communication.md) keeps named private arcs. Our one public apex consumes no private bits.
- [One-apex transitive-core product law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_tournament_transitive_core_one_apex_product_law_20261211.md) supplies another distinct apex contact mechanism. Here the two cover register is local and multiplication is over ordinal block order.

The remaining questions are classification of small k, lower bounds with truly unrestricted cuts, and construction of every admissible odd H. Neither a P/NP separation nor Chan–Pak nor the Tate conjecture follows.