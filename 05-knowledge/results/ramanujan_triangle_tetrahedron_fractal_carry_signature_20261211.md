# Triangle–tetrahedron fractals have a lossless motif carry

**PROVED for the equal-level two-seed family.** At each level choose
either the directed triangle C3 or the unique strong four-vertex
tournament S4, and substitute the same child in each vertex of
the chosen seed. Each finite unlabelled output is an A000568 node.
Either its normalized cyclic-triangle count or its *corrected*
strong-tetrahedron count separately recovers the entire finite
3/4 word, including its order. In the infinite density limit the two
reads determine one another, and their differences obey the exact
scale law `|Δy| ≍ |Δx|^(3/2)`. No ordering or labels on the final
tournament are needed to evaluate either count.

## The tetrahedral carry is a collided triangle, not a fourth free choice

For a tournament H use n=|H|, C=number of cyclic induced triangles,
and Q=number of strongly connected induced four-vertex sets.
Let a macro tournament B with k vertices, T cyclic triangles and
U strong tetrahedra receive identical copies of H. In the resulting
lexicographic substitution,

    n' = k n,
    C' = k C + T n³,
    Q' = k Q + 3 T binom(n,2) n² + U n⁴.

The last line sorts by how many distinct child blocks a four-set meets.
One block gives Q. Two blocks cannot give strong connectivity because
all cross edges point one way. Three blocks give strong connectivity
iff their macro triangle cycles; the duplicated block can be any of
its three sites, regardless of its internal edge. Four blocks read U.
In particular the three-block term is not another free tetrahedral
variable. Its finite correction is exactly the repeated-site carry.

Define x=C/n³ and y=(Q+3C/2)/n⁴. The 3C/2 addition cancels the
−3Tn³/2 in the third line. The resulting updates are independent
affine laws:

    C3:  x ↦ 1/27 + x/9,      y ↦ 1/54 + y/27;
    S4:  x ↦ 1/32 + x/16,     y ↦ 1/64 + y/64.

Here (T,U) are (1,0) and (2,1), respectively. For S4 one can
use the transitive four-vertex order with its longest edge reversed.

## Read the recursion in either direction

Start a finite word with the singleton tail x=y=0 and compose
from the deepest level toward the outside. The interval [0,1/24]
is invariant for the x maps. Its two first-level images are disjoint,
since the S4 image ends at 13/384 < 1/27, the start of the C3 image.
The interval [0,1/52] is invariant for the y maps; the S4 image ends
at 53/3328 < 1/54, the start of the C3 image. Thus either read
identifies the outer seed, then an affine inverse removes it. Stop
at zero for a finite word. It follows that all distinct words give
distinct ordinary tournament classes, even when their vertex counts
are equal. For example, switching adjacent outer levels 34 to 43
changes x by exactly 1/144 and y by exactly 11/3456, independently
of their common deeper child. An outer prefix of size product b
scales the two changes by b^(-2) and b^(-3), respectively.

On infinite words, two addresses sharing a longest common prefix
of size product b have x difference between fixed positive multiples
of b^(-2) and y difference between fixed positive multiples of
b^(-3), by the two first-level gaps. This proves the 3/2 law,
with both the upper and lower comparison. The x read has Hausdorff
dimension d solving 9^(-d)+16^(-d)=1 (d≈0.28024943), by
[Hutchinson §5.3](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf#page=19):
the disjoint interval images supply his open set condition.
The y read has dimension 2d/3; the joint graph has dimension d
because projection to x is bi-Lipschitz on that graph. These
are density-limit statements for this family, not dimension claims
about all tournament limits.

## Where this fits the operation dictionary

The [Pythagorean cut](bucket_tetrahedron_absorption_carry_20261208/README.md)
retains its two legs and closure:
`(a−b)²+(2√(ab))²=(a+b)²`. Here the cross product ab is the
mixed arc budget before any orientations are chosen; oriented
cyclic triangles are additional information. The [Pythagorean
Gaussian chart](micro_macro_descent_atlas_20261205/EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md)
instead models powers by repeated norm-preserving complex composition.
Those two charts must not be conflated.

The [archived f/g completions](f_g_tournament_platonic_three_to_five_20261208.md)
supply two distinct operations: the f-splice adds block sizes and
charges mixed terms; the g-style read retains a branch together
with the rest of its address. The formula for Q' is an oriented
extension of the f-splice record, and the disjoint affine inverse
is a g-style digit read on that record. These are explicit typed
realizations, not claims to uniquely define the original f or g
symbols. Compare the [difference-family warning](difference_families_20261004.md)
about losing the common shift, and the old
[radix-four orientation](simplex_tournament_mod18_20261205/FOUR-LAWS-FRACTAL-TOURNAMENT.md),
which used a weighted valuation tree and a Pfaffian instead of
unweighted motif counts. [S68’s composition archive](../../00-navigation/S68.md)
motivates keeping actual substitution separate from a scalar
multiplication. Equal children are essential here: unequal sizes
make the three-block carry depend on each macro cycle’s weight.
A next test is whether a small set of weighted face counts can
recover **unequal** 3/4 levels or whether exact collisions already
occur at one level.

Replay: independent subset-strong-connectivity enumeration on the
15 boards through depth three (118,986 triples and 1,416,318
four-sets), and exact inverse decoding on all 8,191 words through
depth twelve.

```js
function arc(w,a,b){
 for(let k=0;k<w.length;k++){
  const d=w[k],x=a%d,y=b%d;
  if(x!==y)return d===3?(y-x+3)%3===1:(x===0&&y===3?false:x===3&&y===0?true:x<y);
  a=(a-x)/d;b=(b-y)/d;
 }return false;
}
function connected(A,I){
 for(const i of I){
  let S=new Set([i]);for(let k=0;k<I.length-1;k++)for(const j of I)
   if([...S].some(s=>A[s][j]))S.add(j);
  if(S.size!==I.length)return false;
 }return true;
}
function pred(w){
 let n=1n,C=0n,S=0n;
 for(const a of [...w].reverse()){
  const k=BigInt(a),t=k===3n?1n:2n,h=k===3n?0n:1n;
  [C,S]=[k*C+t*n**3n,k*S+t*3n*n**3n*(n-1n)/2n+h*n**4n];n*=k;
 }return [n,C,S];
}
let checks3=0,checks4=0;
function audit(w){
 const [n,C,S]=pred(w),N=Number(n),A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>arc(w,i,j)));
 let c=0n,s=0n;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){
  c+=BigInt(connected(A,[i,j,k]));checks3++;
  for(let l=k+1;l<N;l++){s+=BigInt(connected(A,[i,j,k,l]));checks4++;}
 }
 if(C!==c||S!==s)throw Error("subsets");
}
function words(n,f,w=[]){f(w);if(n)for(const q of [3,4])words(n-1,f,[...w,q]);}
words(3,audit);
let count=0;
words(12,w=>{
 let [n,c,s]=pred(w);
 for(const k of w){
  const is3=c*27n>=n**3n,other=(2n*s+3n*c)*27n>=n**4n;
  if(is3!==(k===3)||other!==is3)throw Error("first digit");
  const z=n/BigInt(k),T=k===3?1n:2n,Q=k===3?0n:1n;
  c=(c-T*z**3n)/BigInt(k);
  s=(s-T*3n*z**3n*(z-1n)/2n-Q*z**4n)/BigInt(k);
  n=z;
 }
 if(n!==1n||c||s)throw Error("stop");count++;
});
const d=(()=>{let a=0,b=1;for(let j=0;j<44;j++){let x=(a+b)/2;if(9**-x+16**-x>1)a=x;else b=x;}return(a+b)/2;})();
console.log({checks3,checks4,count,d,yDimension:2*d/3});
```
