# The marked four-port decoder has exact distance three on actual regular tournaments

[Hadamard's doubly regular reference bank](https://github.com/eliottcassidy2000/math/commit/e1c3428064eb9a7626ed98b870ca72a5d50f2814) measures the pair entries of B=X S X^T, with X=I+A from a separate known doubly regular tournament A and unknown regular skew-sign S of the same size n. Measurements here are the fourth-trace differences divided by 64. The row-sum proof gives distance three on the whole real space of skew circulations. [Hardy independently proved the exact ordinary-tournament obstruction](https://github.com/eliottcassidy2000/math/commit/885c8fef61e60073a55506081b13ab62577422b6). This note gives the binary square compression form and a distinct bounded-noise regime. Could the finite constraint S_ij∈{−1,1} make the distance larger? **No: every one of the reference triangles is the exact support of a difference between two actual regular tournaments.** By contrast if the unknown tournament is also doubly regular, a deterministic decoder corrects order √n arbitrary corrupted pair readings.

## A triangle lifts into two sign boards

Write J for the all-ones matrix. Put K=(X+J)/2, so K is a literal binary board; the ones on the diagonal are kept. The identities XJ=J and XX^T=(n+1)I−J give X K^T=(n+1)I/2. Choose any three distinct labels a,b,c and their oriented triangle circulation T (entries +1 around the cycle, −1 in reverse). Then Z=K^T T K is skew, has zero row sum, and is nonzero since K is invertible.

It is also **ternary**. The (i,j) entry is the signed double area of the triangle of three points (K_(a,i),K_(a,j)), (K_(b,i),K_(b,j)), (K_(c,i),K_(c,j)) in the unit square. Three corners of that square have signed double area ±1 and repeated corners give zero. Equivalently the two binary difference coordinates range over a hexagon together with its center.

The support of Z has a balanced orientation, hence it has even degree at every vertex. Its complement in the complete graph also has even degrees (n is odd), so orient that complement by Euler tours to get a balanced sign matrix W supported there. Now S_+=W+Z and S_−=W−Z are actual regular sign tournaments. Their measurements differ by
```
X(S_+−S_−)X^T = ((n+1)^2/2) T.
```
This works for every reference triangle. Thus the real-space distance-three result is sharp even on the regular tournament subset. After omitting any pair, take a triangle through it: its two remaining altered reads admit a word one error away from either board. Omitting two incident pairs makes the same pair of boards differ on just one remaining entry; omitting all three comparisons of any triangle can break noiseless recovery. Forest erasures are still repaired by the row-sum equations, as in [Euler's geometric decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/84e54039f124b3c986fc6b9372acd0f77c4d6dd4). This proof does not assert that every triangle-free cycle erasure is ambiguous on the binary subset.

## A different regime when S is also doubly regular

Each centered fan in X has squared norm n−1/n. Since a doubly regular S has operator norm √n on the zero-sum subspace, each true B_ij lies in [−M,M], where M=√n(n−1/n). Clip observations to this interval and retain skew symmetry. If s pair readings were arbitrarily corrupted, the clipped error on each is at most 2M. Use the same inverse X^T B X/(n+1)^2. One wrong pair contributes at most 4M/(n+1)^2 to each decoded entry: the multiplier is the determinant of a two-by-two sign submatrix of X, hence has magnitude at most 2. Therefore simple sign rounding yields S whenever
```
s < (n+1)^2/(4M).
```
This is a deterministic polynomial-time guarantee for order √n arbitrary errors, with no assumption on their magnitude or positions. If locations are known erasures and set to zero, the sufficient bound doubles. Also two distinct doubly regular boards must differ in at least ceil((n+1)^2/(2M)) pair readings, by applying the same estimate to their true difference and noting that some sign entry differs by 2. This gives a distance lower bound, not its exact value for the doubly regular subclass.

## Exact check

The replay constructs and checks both regular tournaments for all 35 reference triangles of Paley(7). The unit-square identity and the Euler orientation prove the construction for all allowed orders.

```js
const n=7, sq=new Set([1,2,4]), mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,a,i)=>s+a*B[i][j],0))), tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const X=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j||sq.has((j-i+n)%n)?1:-1));
const K=X.map(r=>r.map(x=>(1+x)/2));
let total=0;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
 const T=Array.from({length:n},()=>Array(n).fill(0));
 for(const [i,j] of [[a,b],[b,c],[c,a]]){T[i][j]=1;T[j][i]=-1;}
 const Z=mul(tr(K),mul(T,K));
 if(Z.some(r=>r.reduce((x,y)=>x+y)!==0||r.some(v=>Math.abs(v)>1)))throw Error("ternary circulation");
 const U=Z.map((r,i)=>r.map((v,j)=>i!==j&&!v));
 const W=Z.map(r=>r.map(()=>0));
 for(let i=0;i<n;i++)while(U[i].some(Boolean)){
  let v=i;
  do{const j=U[v].indexOf(true);if(j<0)throw Error("open Euler walk");U[v][j]=U[j][v]=false;W[v][j]=1;W[j][v]=-1;v=j;}while(v!==i);
 }
 for(const s of [-1,1]){
  const board=W.map((r,i)=>r.map((v,j)=>v+s*Z[i][j]));
  if(board.some((r,i)=>r.reduce((x,y)=>x+y)!==0||r.some((v,j)=>i!==j&&Math.abs(v)!==1)))throw Error("illegal sign board");
 }
 const D=mul(X,mul(Z,tr(X)));
 if(D.some((r,i)=>r.some((x,j)=>2*x!==32*T[i][j])))throw Error("measurement");
 total++;
}
if(total!==35)throw Error("triangle count");
```
