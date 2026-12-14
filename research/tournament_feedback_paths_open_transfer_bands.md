# Recover an open path determinant with one closed tournament board

The [tied tournament seam](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4) recovers the characteristic polynomial of a binary board while forgetting its open entries. A marked feedback attachment repairs an identifiable part of that loss: **a single larger binary board exposes all characteristic coefficients of a specified open transfer matrix**, including its determinant. No independent weight variable is needed in the board.

## One edge edit reads an open walk

For a binary directed adjacency matrix M put f(z)=det(I−zM), R(z)=(I−zM)^−1, with outgoing arcs indexing rows. Toggle the entry (b,a), writing its signed change as δ=1−2M_ba. The determinant lemma gives
```
f_after(z)−f(z)=−δ z f(z) R_ab(z).
```
A spectral difference therefore detects the shortest directed a-to-b path: if its length is d, the first nonzero term has degree d+1 and coefficient −δ times the number of shortest paths. If no path exists the difference vanishes. The board edit is a legitimate one-bit change in the cross arcs of the tournament. It is not a claim about reversing a tournament arc of M itself while keeping all other directed entries fixed in both directions.

## Close all marked ports at once

Select k sources a_i and k sinks b_i, with all terminals distinct for the graph interpretation, and let R_AB be the k by k submatrix with these ordered rows and columns. Add a return path of the *same* length L=n+1 from each b_i to its paired a_i, using disjoint new internal vertices. Let M* be the augmented binary adjacency matrix. Then
```
det(I−zM*) = sum_{j=0}^k (−1)^j z^(j L) f(z) e_j(R_AB(z)).
```
For the proof, eliminate the internal vertices of each return path in a Schur complement. Its internal triangular block has determinant one and gives the rank-one edge z^L E_{b_i,a_i}. Apply the matrix determinant lemma with all k ports to obtain det(I_k−z^L R_AB) times f. To see why no degree bands overlap, first put formal parameters t_i on the rank-one edges. The coefficient of any product of j distinct t_i in det(I−zM−sum_i t_i E_{b_i,a_i}) uses j constant marked entries, leaving n−j entries of degree at most one. Hence f(z)e_j(R_AB) is a polynomial of degree at most n−j. The blocks starting at jL have disjoint supports. In particular the initial block recovers f, and the last, after the known sign and shift, recovers f·det R_AB. The tied-seam theorem realizes the augmented characteristic polynomial on actual marked tournaments; its averaging cost is not removed by this construction.

## A DAG test, and the cancellation that defeats an unmarked read

For a DAG, f=1. The [Lindström–Gessel–Viennot path determinant](https://doi.org/10.1016/0001-8708(85)90121-5) gives det R_AB as the signed path-length sum over vertex-disjoint routings from the source set to the sink set, with arbitrary pairing. The signs matter. On the directed two-by-two complete bipartite board, disjoint pairs exist but the determinant is identically zero. Subdividing its four arcs to lengths 1,2,4,8 in row order instead gives z⁹−z⁶. More generally the edge set of a vertex-disjoint routing uniquely determines its pairing when the terminals are distinct. Distinct powers-of-two edge lengths therefore separate all routing monomials deterministically, at exponential vertex cost.

There is a polynomial-size randomized version for the yes/no **set-to-set** routing test. Independently assign each original arc a length uniform in [1,2|E|] and replace it by a directed chain of that length. By the [Mulmuley–Vazirani–Vazirani isolation lemma](https://ics.uci.edu/~vazirani/MVV.pdf), if the family of routing edge sets is nonempty, a unique minimum-length routing occurs with probability at least one half. Its signed term cannot cancel, so the top band of the one augmented-board characteristic polynomial detects the routing. An empty family always gives zero. Repeat to reduce the one-sided error. This is a representation via a single marked board per trial, not a complexity bound for observing its Pfaffian averages and not an algorithm for prescribed terminal pairings.

The [older rooted chord-necklace census](https://github.com/eliottcassidy2000/math/commit/d93519e3cb85a1e33b1e1a21a609d476567283ce) suggested retaining open paths by their marked closures rather than assuming ordinary cycles remembered the endpoints. Here the feedback ports and their registration are part of the data; no descent across residue places is claimed.

## Replay

The six nonzero evaluation tests compare the closed feedback bands against the open rank-one and mixed-edit reads. The unweighted and subdivided binary boards explicitly distinguish cancellation from nonexistence.

```js
function det(A){
 A=A.map(x=>x.slice());const n=A.length;let prev=1n,sign=1n;
 for(let k=0;k<n-1;k++){
  let j=k;while(j<n&&A[j][k]===0n)j++;if(j===n)return 0n;
  if(j!==k){[A[k],A[j]]=[A[j],A[k]];sign=-sign;}
  const d=A[k][k];
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(d*A[i][j]-A[i][k]*A[k][j])/prev;
  for(let i=k+1;i<n;i++)A[i][k]=0n;
  prev=d;
 }
 return n?sign*A[n-1][n-1]:1n;
}
function probe(M,z,as,bs){
 const n=M.length,k=as.length,f=A=>det(A.map((r,i)=>r.map((x,j)=>(i===j?1n:0n)-z*x)));
 let d=0n,D=1n;for(let i=0;i<k;i++)D*=1n-2n*M[bs[i]][as[i]];
 for(let bits=0;bits<1<<k;bits++){
  const X=M.map(r=>r.slice());let a=0;
  for(let i=0;i<k;i++)if(bits>>i&1){a++;X[bs[i]][as[i]]=1n-X[bs[i]][as[i]];}
  d+=((k-a)%2?-1n:1n)*f(X);
 }
 const denom=(-z)**BigInt(k)*f(M)*D;
 if(!denom||d%denom)throw Error("division not exact in DAG");
 return d/denom;
}
const K=[[0n,0n,1n,1n],[0n,0n,1n,1n],[0n,0n,0n,0n],[0n,0n,0n,0n]];
for(const z of [1n,2n,3n,5n]){
 if(probe(K,z,[0],[2])!==z||probe(K,z,[0,1],[2,3])!==0n)throw Error("unweighted cancellation");
}
let count=4,edges=[];
for(const [a,b,L] of [[0,2,1],[0,3,2],[1,2,4],[1,3,8]]){
 let last=a;for(let k=1;k<L;k++){edges.push([last,count]);last=count++;}edges.push([last,b]);
}
const M=Array.from({length:count},()=>Array(count).fill(0n));for(const [a,b] of edges)M[a][b]=1n;
for(const z of [1n,2n,3n,5n]){
 if(probe(M,z,[0,1],[2,3])!==z**9n-z**6n)throw Error("subdivision");
}

function close(G,as,bs,L){
 let n=G.length,edges=[];
 for(let i=0;i<G.length;i++)for(let j=0;j<G.length;j++)if(G[i][j])edges.push([i,j]);
 for(let i=0;i<as.length;i++){
  let last=bs[i];for(let r=1;r<L;r++){edges.push([last,n]);last=n++;}edges.push([last,as[i]]);
 }
 const B=Array.from({length:n},()=>Array(n).fill(0n));for(const [i,j] of edges)B[i][j]=1n;return B;
}
for(const G of [K,M]){
 const L=G.length+1,B=close(G,[0,1],[2,3],L);
 for(const z of [1n,2n,3n]){
  const q=det(B.map((r,i)=>r.map((a,j)=>(i===j?1n:0n)-z*a)));
  const x=probe(G,z,[0],[2])+probe(G,z,[1],[3]);
  const y=probe(G,z,[0,1],[2,3]);
  if(q!==1n-z**BigInt(L)*x+z**BigInt(2*L)*y)throw Error("closed bands");
 }
}
```
