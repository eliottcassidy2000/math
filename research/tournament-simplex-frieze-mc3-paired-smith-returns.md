# Three views of a tournament simplex: signed friezes, paired Smith stages, and MC3 returns

The archived [chirotope and frieze theorem](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md) permits determinant *signs* over the reals. Here the entries themselves are prescribed to be +1 or −1. This is a different, much more rigid problem. We connect it to the [simplex–cuboid edge dictionary](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/07-reflections/simplex-cuboid-duality.md) and the [MC3 single-cycle gcd chart](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md). MC3 here means the recovered functional-digraph cycle problem, not rank-three Max-Cut.

## One form on the simplex, many frieze planes

Put a tournament's skew sign matrix S on the labelled vertices of the (n−1)-simplex. A frieze plane with two rows x,y contributes the determinant array x∧y. A sum of r such arrays has rank at most 2r over a field, and every alternating form of rank 2r admits such a decomposition by successively splitting an alternating pair. The determinant coordinates are allowed to be signed; this is **not** a decomposition into positive Conway–Coxeter polygons.

Over Q every tournament needs exactly floor(n/2) planes; in fact this is true in characteristic two too. Every even principal matrix reduces mod 2 to the all-off-diagonal-one matrix. That matrix is J+I, and for even order its square is I. The rational rank is therefore maximal. For the simplex–cuboid chart, the cross-shore rectangle B alone gives the alternating matrix [[0,B],[-B^T,0]], with two copies of the ordinary Smith factors of B. In a real full tournament the two same-shore triangles supply the diagonal blocks instead of zeros, so they cannot be omitted when composing or inferring the ranks.

## The missing MC3 data are paired and named

Alternating Smith reduction over Z gives blocks d_i J_2, with successive d_i dividing the next, and one zero coordinate at odd n. One proof is to use a smallest attainable positive pairing of two basis vectors as pivot; Euclidean basis changes force it to divide every entry. Clear its two rows and columns by simultaneous row/column basis changes and repeat. The original entries are ±1, so d_1=1; the mod-2 calculation makes all nonzero d_i odd.

On each block let g_i=gcd(d_i,N). Both diagonal coordinates in Smith form have g_i choices in the homogeneous completion over Z/N. Equivalently the two **separately named** MC3 returns of the N-cycle by d_i steps split into g_i cycles of length N/g_i. The product of the separate circle counts is the kernel size on n labels:
```
|ker(S mod N)| = N^(n mod 2) · product_i g_i^2 .
```
There is also a basis-free count: use all n commuting translations on (Z/N)^n, one for each column of S, and count joint orbits. They are cosets of im S; their number equals |ker S| on this finite carrier. Recording only one **synchronous** cycle permutation instead destroys the count. In Smith coordinates that permutation adds (d_1,d_1,d_2,d_2,...) simultaneously (zero in a radical coordinate). As d_1=1 for n≥2, every synchronous orbit has length N and the count is always N^(n−1), regardless of the other d_i. Thus two complete meanings of “taking all returns together” differ: the marked action retains the torsion; one diagonal generator forgets it.

At N=q^k, half the excess valuation log_q |ker|−k(n mod 2) is Σ_i min(k,v_q(d_i)). First differences count blocks surviving each height; all heights recover the local Smith factors. This is an exact finite comparison, not positive MC3 division nor a common absolute-shtuka carrier.

## Two sharp first examples

1. **One plane at 3 stops at four vertices; two stop at seven.** Over F3 the nonzero scalars are exactly ±1, so a rank-at-most-2r tournament simplex is exactly a list of projective points in F3^(2r) that are pairwise nonorthogonal for the standard alternating form, with a choice of representative per point. Pairwise nonorthogonality automatically makes the points distinct, and changing representatives is tournament switching. This is the standard [partial ovoid condition](https://onlinelibrary.wiley.com/doi/full/10.1002/jcd.21864) for a symplectic polar space. At r=1 it allows all four points. At r=2 the 40-point exhaustive certificate below gives 2,880 seven-sets and no eight-set; for example use (1000),(0100),(1100),(1210),(1201),(1211),(1221). Thus mod 3 a seven-vertex tournament can fit two signed planes, while every eight-vertex tournament needs at least three.
2. **Six vertices are the first at which depth 9 reads what depth 3 misses.** Fix all arcs from vertex 0 outward by switching. Start from all other arcs pointing from smaller to larger. Flipping just (1,3) yields absolute Pfaffian 3; flipping (1,5) and (2,4) instead yields 9. In both cases the mod-3 rank is 4 (it cannot be 2 by the four-point capacity); hence the Smith block lists are (1,1,3) and (1,1,9). Indeed the product of the d_i is the absolute Pfaffian, and at most one d_i can be divisible by 3. Both mod-3 fibers have size 9, but mod-9 fibers have sizes 9 and 81. On at most five vertices no such valuation-2 block exists: every 4-Pfaffian is ±1 or ±3, and if rank over Q is 4 the product of its two block factors divides every 4-Pfaffian. The normalized six-vertex census of |Pf| is 1:480, 3:240, 5:144, 7:120, 9:40.

## Replays

```js
const v=[];
for(let i=1;i<81;i++){
 const a=Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3);
 if(a.find(Boolean)===1)v.push(a);
}
const alternating=(a,b)=>(a[0]*b[1]-a[1]*b[0]+a[2]*b[3]-a[3]*b[2])%3;
const orbit=v.map(a=>v.reduce((m,b,i)=>alternating(a,b)?m|(1n<<BigInt(i)):m,0n));
const addr=new Map(v.map((_,i)=>[1n<<BigInt(i),i]));
const counts=[];
function cliques(P,n){
 counts[n]=(counts[n]||0)+1;
 while(P){const b=P&-P; P^=b; cliques(P&orbit[addr.get(b)],n+1);}
}
cliques((1n<<40n)-1n,0);
if(counts.join()!=="1,40,540,3240,9450,13824,10080,2880")throw Error(counts);
function pf(A,I){
 if(!I.length)return 1;
 let s=0;
 for(let j=1;j<I.length;j++)
  s+=(j%2?1:-1)*A[I[0]][I[j]]*pf(A,I.slice(1).filter((_,k)=>k!==j-1));
 return s;
}
const E=[];
for(let i=1;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const H={};
for(let m=0;m<1024;m++){
 const A=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>Math.sign(j-i)));
 for(let k=0;k<10;k++)if(m>>k&1){
  const [i,j]=E[k]; A[i][j]=-1; A[j][i]=1;
 }
 const t=Math.abs(pf(A,[0,1,2,3,4,5]));H[t]=(H[t]||0)+1;
 if((m===2&&t!==3)||(m===40&&t!==9))throw Error("named witnesses");
}
if(Object.values(H).join()!=="480,240,144,120,40")throw Error("Pfaffian histogram");
```

For the shared problem: this identifies a history mark a local seam transport must retain. It does not give an embedding of arbitrary frieze planes in an equal-area square or constrain P versus NP. The random archive cues were [Collatz landing versus strip entropy](https://github.com/eliottcassidy2000/math/commit/a810b9bb4bd2cde7d4dbdac5d82619a6122337aa), [Petersen planar shadows and retained marks](https://github.com/eliottcassidy2000/math/commit/3060d3a180007136fdd99e6074a9027a79b59a36), and [Berggren orientation versus global elliptic rank](https://github.com/eliottcassidy2000/math/commit/4f76817e1fe18510d57488005b3ae19ac086e488).
