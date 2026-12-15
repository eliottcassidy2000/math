# The two-by-two final-lift rank cover over F3 and F4

In the [last-lift Smith covering model](https://github.com/eliottcassidy2000/math/blob/f7455d6e2d0636b94a812839af71592a0781b616/research/project11_higher_rank_smith_pivot_clock_rank_metric_bank.md), the one-unit tolerance at a fixed old two-plane requires covering $M_2(\mathbf F_q)$ with balls of rank radius one. The exact cover sizes at q=2,3,4 are **3,5,7**. For every q≥3 the size lies in [q+2,2q−1]. In particular the ball-volume lower bound q is not sharp. The q=3 proof is combinatorial; q=4 uses a short finite check of 27 symmetry-reduced initial triples. This does not assert that 2q−1 is exact at larger q.

## Column-sweep bounds

Write a matrix as a pair of columns (x,y). A center (a,b) covers the whole y-plane when x=a. For x≠a it covers exactly the affine line b+span(x−a) of choices for y. For an upper bound take one fixed a and choose b on the union of two nonparallel affine lines. Every affine line meets at least one of them. This gives 2q−1 centers (and the binary three-center construction).

Suppose q≥3 and there are q+1 centers. If necessary pad smaller covers to this size. In a plane, q+1 lines covering all points cannot have a direction appearing 2 through q−1 times: take a missing parallel line, which the remaining ≤q−1 lines cannot cover. Consequently every line joining two distinct first-column centers contains at least q centers counted with multiplicity. Indeed, if it had fewer, select x on that line not used as a first column; the forbidden direction recurs 2 through q−1 times.

If three first columns A,B,C were noncollinear, the lines AB and AC force multiplicity at least q−1 at A, and similarly at B and C. This exceeds q+1 centers for q≥3. Therefore all first columns lie on a line L. If there are two distinct ones, take x outside L. Coincident sweep directions then come exactly from duplicate first columns. Since L has only q points, some direction repeats, and hence one first column a occurs q times with one other b. For every x outside L the q parallel y-lines from a must be distinct; as x−a crosses all directions except L, every difference between the second columns of those q centers must be parallel to L. Thus at x on L but different from a,b, those q centers all give the same y-line and the remaining center gives only one other. Two parallel lines cannot cover when q≥3.

If instead all first columns equal a, the q+1 second columns would meet every affine line in their plane. In each direction exactly one parallel line then contains two of them and the others one each. Counting pairs gives q+1 pairs, contrary to binom(q+1,2)>q+1. This proves the lower q+2. At q=2 no two centers cover: if their first columns differ take x off their line, giving two nonparallel y-lines; if equal take x−a parallel to their nonzero second-column difference, giving one y-line. Hence q=2,3 are sharp without search.

## Exact check at q=4

Translate a center to 0. By invertible left and right multiplication move any second center to E11 or the identity, according to its rank. Under the stabilizer of that ordered pair there are respectively 9 and 18 orbits of possible distinct third centers. For each representative, recursively choose an uncovered matrix; any extension must add a center in its rank-one ball. Memoized recursion needs check only three more centers. No cover with six results, while the column construction gives seven. Matrices are encoded row-first in two-bit digits; F4 is represented by t²+t+1.

~~~js
const N=256,mu=(a,b)=>{const v=(b&1)*a^((b>>1)*(a<<1));return v&4?v^7:v;};
const X=Array.from({length:N},(_,i)=>[i&3,i>>2&3,i>>4&3,i>>6&3]);
const det=X.map(([a,b,c,d])=>mu(a,d)^mu(b,c));
const Z=det.flatMap((v,i)=>v?[]:[i]),GL=det.flatMap((v,i)=>v?[i]:[]);
function mul(x,y){
 const [a,b,c,d]=X[x],[e,f,g,h]=X[y];
 return (mu(a,e)^mu(b,g))|((mu(a,f)^mu(b,h))<<2)|
  ((mu(c,e)^mu(d,g))<<4)|((mu(c,f)^mu(d,h))<<6);
}
const P=X.map((_,x)=>X.map((_,y)=>mul(x,y)));
const U=(1n<<256n)-1n,B=X.map((_,x)=>Z.reduce((m,z)=>m|(1n<<BigInt(x^z)),0n));
const index=new Map(X.map((_,i)=>[1n<<BigInt(i),i])),memo=new Set();
function can(M,d){
 if(!M)return true;if(!d)return false;
 const x=index.get(M&-M);
 if(d===1)return Z.some(z=>(M&~B[x^z])===0n);
 const k=M.toString(36)+':'+d;if(memo.has(k))return false;
 if(Z.some(z=>can(M&~B[x^z],d-1)))return true;
 memo.add(k);return false;
}
const counts=[];
for(const A of [1,65]){
 const T=[];for(const l of GL)for(const r of GL)if(P[P[l][A]][r]===A)T.push([l,r]);
 const seen=new Set([0,A]);let n=0;
 for(let x=1;x<N;x++)if(!seen.has(x)){
  n++;for(const [l,r]of T)seen.add(P[P[l][x]][r]);
  if(can(U&~(B[0]|B[A]|B[x]),3))throw Error('six centers');
 }
 counts.push(n);
}
if(counts.join()!=='9,18')throw Error('orbit count');
~~~

There are (q²+1)(q²+q+1) old two-planes in four dimensions. Thus for the depth-two independent-fiber clock, exact banks and one-unit-loss banks have respectively 16, 81, 256 and 3, 5, 7 choices in each old prefix at q=2,3,4. The result concerns the supplied clock model, not source-selected choices or cross-prime compatibility.
