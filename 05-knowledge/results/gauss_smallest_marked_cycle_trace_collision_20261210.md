# The smallest full marked-cycle determinant collision is at 12

Littlewood asked for non-dihedral masks with the same entire marked determinant, not just the same pair autocorrelation. The smallest cycle is **12**, with exactly one pair of different bracelet classes at that size:
```
001011001101       marks {2,4,5,8,9,11}
001011010011       marks {2,4,5,7,10,11}.
```
The two masks themselves are identified here only up to rotation and reflection; their complements exchange the two bracelet classes. The equality is symbolic, and minimality is verified by the complete finite replay below.

## Why the first collision is exact

For diagonal values x at unmarked vertices and y at marks, put M(v)=[[v,-1],[1,0]]. The full determinant equals the trace of the cyclic transfer product minus 2. This is the cycle continuant in [Littlewood's marked-determinant proof](https://github.com/eliottcassidy2000/math/commit/1473f5253256ffc6590668887a095e0d90f337a8): the trace equals the continuant on the full word minus that on the interior word, and the two oriented full-cycle terms are −2. Put y=x+t to recover the original variables.

Rotate each word left by one place and use blocks X=01, Y=10. The resulting two words are X² Y X Y² and X² Y² X Y. Their traces agree for **any** two 2×2 determinant-one matrices X,Y: expand each square using X²=tr(X)X−I and Y²=tr(Y)Y−I, and the four resulting traces agree by cyclic permutation. At the level of two abstract letters this is a reversal identity; substituting nonpalindromic blocks turns it into a non-dihedral identity on the underlying marked cycle. It is an elementary instance of the broader [SL2 trace-equivalence setting](https://www.math.purdue.edu/~eremenko/Pdf/horowitz.pdf).

A compact form of the common determinant is
```
 (c−2)(s² c+1),
 s=xy−2,   c=xy(xy−2)−x²−y²+2.
```
Indeed tr(X)=tr(Y)=s and tr(XY)=c for the two transfer blocks, and the same square expansion gives their common trace s² c(c−2)+c. The symbolic identity proves a family under any replacement pair of transfer blocks; it does not guarantee that every replacement remains non-dihedral.

By the rooted-gadget Schur complement, if a fixed rooted graph H is attached by an edge at each mark, the two resulting adjacency characteristic polynomials agree: multiplication by the same power of chi_H and substitution of the same cofactor ratio preserve equality. For every nonempty finite rooted tree H the two graphs are nevertheless nonisomorphic. Their unique cycle recovers the marked positions as exactly the cycle vertices with a neighbor off that cycle, and its only automorphisms are dihedral.

## Minimality and uniqueness at 12

The replay visits all bit strings at each size and keeps the lexicographically least representative among all rotations and reverse rotations. Counts at lengths 3 through 12 are 4, 6, 8, 13, 18, 30, 46, 78, 126, 224. Equality of polynomials implies equality of both modular evaluations, so a modular mismatch rigorously excludes every untested pair. There is no fingerprint collision up through length 11 and just one at 12. The colliding pair is also compared at every node (x,y) with nonnegative integer coordinates x+y<=12 using exact BigInt. These nodes are unisolvent for polynomials of total degree <=12: in the product binomial basis, increasing x+y yields a triangular matrix with diagonal 1. The symbolic identity above independently proves equality of that pair.
```js

function* bracelets(n){
 for(let mask=0;mask<2**n;mask++){
  const s=mask.toString(2).padStart(n,"0"), v=[...s].reverse().join("");
  if([s+s,v+v].every(u=>Array.from({length:n},(_,j)=>u.slice(j,j+n)).every(w=>s<=w)))
    yield [...s].map(Number);
 }
}
function val(w,x,y,p){
 let a=1,b=0,c=0,d=1;
 for(const q of w){const v=q?y:x;[a,b,c,d]=[(v*a-c)%p,(v*b-d)%p,a,b];}
 return ((a+d)%p+p)%p;
}
function exactVal(w,x,y){
 let a=1n,b=0n,c=0n,d=1n;
 for(const q of w){const v=q?y:x;[a,b,c,d]=[v*a-c,v*b-d,a,b];}
 return a+d;
}
function exact(w,v){
 for(let x=0;x<=w.length;x++)for(let y=0;y<=w.length-x;y++)
   if(exactVal(w,BigInt(x),BigInt(y))!==exactVal(v,BigInt(x),BigInt(y)))return false;
 return true;
}
function sweep(max){
 const report=[];
 for(let n=3;n<=max;n++){
  const M=new Map(),hits=[];let count=0,tested=0;
  for(const w of bracelets(n)){
   const s=w.join('');count++;
   const h=val(w,19,57,100000007)*1000003+val(w,37,13,1000003),v=M.get(h)||[];
   for(const old of v){tested++;if(exact(w,old))hits.push([old.join(''),s]);}
   v.push(w);M.set(h,v);
  }
  report.push({n,count,tested,hits});if(hits.length)break;
 }
 return report;
}
const out=sweep(12);if(out.length!==10||out.slice(0,-1).some(row=>row.hits.length)||out.at(-1).hits.map(x=>x.join('/')).join()!=='001011001101/001011010011')throw Error('certificate');
console.log(out);

```
