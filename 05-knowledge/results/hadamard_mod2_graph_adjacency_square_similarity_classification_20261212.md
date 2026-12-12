# Which Jordan data can come from a graph adjacency square mod 2?

The [cospectral Gram trade](https://github.com/eliottcassidy2000/math/commit/97845f68e26ebf895bb1a5b615d2c84af6c6f516) exposed a length-six obstruction. There is an exact all-order classification of the possible **similarity types**. This does not claim that a prescribed marked matrix of an allowed type is itself a square, nor that a modular square lifts integrally.

Let G be any n-by-n matrix over F2. For each monic irreducible p let g_j(p) be the number of elementary divisors p^j of G. There is a simple graph with adjacency A for which A^2 is **similar to** G over F2 if and only if:

1. For all p != X and all j, g_j(p) is even.
2. For p = X, scan the g_j in descending j. Start a_(max+1)=0; if g_j<a_(j+1), reject. Otherwise set a_j=(g_j-a_(j+1)) mod 4 using the least residue. If every step passes, accept.

The second rule is equivalent to a nonnegative solution of
```
g_j = a_j + a_(j+1) + 4 b_j   for every j>=1.
```
This is a descending greedy test, not candidate enumeration: all solutions force the same residues of a_j mod 4, and taking the least residue leaves the most space on the next level.

## Necessity: the odd read sees every primary component

For symmetric zero-diagonal A, every odd power is alternating, since A^(2k+1)=(A^k)^T A A^k. More generally, A f(G) is alternating for every polynomial f over the algebraic closure. Pick f to project onto a primary component of G and then apply a chosen power of G-lambda there. At lambda!=0, A is invertible on that component, so every rank of the corresponding Jordan nilpotent power of G must be even. Successive rank differences then give even multiplicity for each block size. This works for irreducibles of either parity of degree: extend scalars first, rather than taking ranks of an entire rational primary block at once.

At lambda=0, A is nilpotent. Each even-length Jordan block 2j of A must occur an even number of times: subtract the ranks of A^(2j-1) and A^(2j+1) projected onto the nilpotent part and reduce mod 2. A block of odd length 2j-1 squares to sizes j and j-1 (size zero is omitted). Two paired even blocks of length 2j square to four blocks of size j. These are exactly the adjacent pairs and quartets in condition 2.

## Sufficiency: build the root and the integral-looking basis together

Build a vector space with a nondegenerate symmetric bilinear form B, and an operator A with BA alternating. Once B is nonalternating it is congruent to the identity over F2, and in that basis A is symmetric with zero diagonal, hence literally a simple graph adjacency. For completeness, split off norm-one vectors first. If an alternating plane with basis f,g remains and e is a norm-one vector orthogonal to it, e+f, e+g, e+f+g are three orthonormal vectors; this absorbs the plane.

For an odd nilpotent chain of length l, take A to be the superdiagonal shift N and B the reversal matrix R_l. Then B is nonalternating and R_l N is alternating (its nonzero antidiagonal has no diagonal entry when l is odd). For paired even nilpotent chains, use the off-diagonal B with both cross-block matrices R_l and diagonal blocks zero, and A = N direct sum N. Then both B and BA are alternating. If a nonalternating ambient form is still needed, add a single 1 to the B diagonal at the top generator of one chain. That diagonal rank-one operation annihilates N on its right, preserving BA; it preserves nonsingularity as the corresponding diagonal of the inverse of the old alternating form is zero. This gives exactly the nilpotent root blocks prescribed by the greedy solution.

For a pair of elementary divisors p^j with p != X, choose a root mu of p in F_(2^deg p) and work on one chain of length l=2j. Set A=mu I+N and B=R_l A^(-1) over this field. It is symmetric and nonsingular, and BA=R_l is alternating. B is not alternating: the nonzero coefficient of N in A^(-1) creates a nonzero diagonal in R_l A^(-1), at a position not shared by any other power of N. Taking the field trace of B gives a nondegenerate symmetric form over F2, still nonalternating (scale a vector of nonzero norm by a scalar whose squared multiple has nonzero trace). The trace of BA remains alternating. The square has two chains of length j with eigenvalue mu^2, in the same rational irreducible p. Orthogonally sum all the blocks. This constructs a representative of every allowed type.

## Generating function

The normalized a_j in {0,1,2,3} and b_j>=0 are unique for each allowed nilpotent type. The corresponding dimension is sum_j [(2j-1)a_j+4j b_j], so its generating function simplifies to
```
product_j (1-x^(8j))^(-1) * product_j (1-x^(2j-1))^(-1).
```
Thus nilpotent types alone are counted by partitions into odd parts and multiples of eight. For the nonzero primaries, independently for each j, pair multiplicity and then use unique factorization of monic F2 polynomials with nonzero constant. Their degree series is (1-y)/(1-2y), giving the further product
```
product_(j>=1) (1-x^(2j))/(1-2x^(2j)).
```
The full series begins 1,1,2,3,6,8,15 at dimensions zero through six.

## Exhaustive replay through dimension six

The code enumerates all labeled alternating adjacency matrices and compares their squared elementary divisors with the independently generated types allowed by the two rules. The count includes all 32,768 roots at dimension six, not just matrices already in a chosen canonical basis.

```js
const deg=p=>31-Math.clz32(p);
function rem(p,f){while(p&&deg(p)>=deg(f))p^=f<<(deg(p)-deg(f));return p;}
function irreducibles(n){
 const L=[];
 for(let p=2;p<1<<(n+1);p++){
  if(deg(p)>n)break;
  if(!L.some(f=>2*deg(f)<=deg(p)&&rem(p,f)===0))L.push(p);
 }
 return L;
}
function product(A,B){return A.map(a=>{let z=0;for(let i=0;i<B.length;i++)if(a>>i&1)z^=B[i];return z;});}
function rank(A){A=A.slice();let r=0;for(let j=0;j<A.length;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function evalp(A,p){
 let Q=A.map((_,j)=>1<<j);
 for(let i=deg(p)-1;i>=0;i--){Q=product(Q,A);if(p>>i&1)for(let j=0;j<Q.length;j++)Q[j]^=1<<j;}
 return Q;
}
function data(A,P){
 const n=A.length,T=[];let taken=0;
 for(const p of P){
  const e=deg(p), B=evalp(A,p);let Q=B,t=n-rank(Q);if(!t)continue;
  let del=[t/e];
  for(let k=2;;k++){Q=product(Q,B);const u=n-rank(Q);del.push((u-t)/e);if(u===t)break;t=u;}
  let m=del.slice(0,-1).map((x,i)=>x-del[i+1]);T.push(p+':'+m.join(','));taken+=t;if(taken===n)break;
 }
 return T.join(';');
}
function nilOK(m){let a=0;for(let j=m.length-1;j>=0;j--){if(m[j]<a)return false;a=(m[j]-a)%4;}return true;}
function predicted(n,P){
 const T=new Set();
 function rec(i,left,z){
  if(!left){T.add(z.join(';'));return;}
  if(i===P.length)return;
  rec(i+1,left,z);
  const p=P[i],e=deg(p),v=Array(n/e|0).fill(0);
  function states(j,L){
   if(j===v.length){
    if(L===left)return;
    const w=v.slice();while(!w.at(-1))w.pop();
    if(p!==2||nilOK(w))rec(i+1,L,[...z,p+':'+w.join(',')]);
    return;
   }
   const step=p===2?1:2;
   for(let t=0;t*(j+1)*e<=L;t+=step){v[j]=t;states(j+1,L-t*(j+1)*e);}
  }
  states(0,left);
 }
 rec(0,n,[]);return T;
}
for(let n=1;n<=6;n++){
 const P=irreducibles(n), writes=[], got=new Set();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)writes.push([i,j]);
 for(let m=0;m<1<<writes.length;m++){
  const A=Array(n).fill(0);
  writes.forEach(([i,j],k)=>{if(m>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  got.add(data(product(A,A),P));
 }
 const want=predicted(n,P);
 if(want.size!==got.size||[...want].some(x=>!got.has(x)))throw Error([n,[...want],[...got]]);
 console.log([n,1<<writes.length,got.size]);
}
```
