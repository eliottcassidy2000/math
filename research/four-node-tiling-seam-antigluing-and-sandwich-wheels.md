# Paired four-node packets: twelve free seam repairs and no reflection symmetry

**Proved.** Fix the all-ones isotropic line on each of two size-four \((1,1,1,5)\) tiling packets. There are exactly **12** free quadratic gluings containing both marks. Exactly **two** induce identity identification of the binary seam, and exactly **six** respect the diagonal cyclic rotation. **None** respects even a single reflection, including after an arbitrary consistent relabeling of reflections on the other side. The prime-wheel comparison below gives a separate exact obstruction for the \(3/4\) and \(9/4\) rails.

## The two leftover halves are one marked plane

Take \(R=\mathbb Z/4\), and on \(R^4\) use \(q(x)=(x_1^2+x_2^2+x_3^2+5x_4^2)/8\bmod1\). A gluing here means a maximal self-perpendicular subgroup on which \(q=0\). As in the [four-vertex tiling census](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md), the three singleton fibers are separately marked, with the five-tiling fiber held fixed. The \(S_3\) below permutes the singleton **coordinates of this quadratic model**. It need not preserve all the directed meanings of the three metagraph nodes.

The line \(W=R(1,1,1,1)\) is isotropic. In \(W^\perp/W\), subtract the fourth coordinate times its generator, getting the unique representative \((x,-x+y,-y,0)\). Thus the remaining marked plane is \(R^2\) with \(q=F/4\), \(F=x^2-xy+y^2\bmod4\). Its binary reduction is 1 on all three nonzero vectors. Its only isotropic subgroup of order 4 is \(2R^2\), so the single-packet gluing containing \(W\) has group \(R\oplus(\mathbb Z/2)^2\). This retains more information than the total phase or the abstract torsion count.

For two packets, quotient by \(W\oplus W\). A free gluing containing both lines descends to a free rank-two subgroup in the sum of the two planes: the lines are primitive even in the ambient module, hence in the gluing. Its mod-2 projection to either plane is bijective because the binary form is anisotropic on each individual plane. Consequently it is exactly the graph of an invertible \(A\) such that \(F(Av)=-F(v)\). Conversely its inverse image is a free rank-four gluing. Indeed the quotient map is split over \(R\) and the graph is free; the inverse image is the sum of the two marked free lines and a lift of the graph.

One anti-isometry is \(A_0=\begin{pmatrix}1&2\\2&3\end{pmatrix}\), which reduces to the identity. The isometry group of \(F\) has order 12: singleton permutations realize all six permutations of the three nonzero binary vectors, and in the identity kernel \(I+2B\) the condition \(v^tJBv=0\) forces \(B=0\) or \(I\), where \(J\) is the binary alternating polar matrix. Thus the anti-isometries are \(A_0(\pm G)\) with \(G\cong S_3\), and just \(\pm A_0\) have identity binary read.

The singleton transposition \(s:(x,y)\mapsto(-x+y,y)\) has the primitive minus-eigenline \(y=0\); all primitive vectors on it have \(F=1\). The same holds for every conjugate transposition. Any anti-isometry would send those vectors to \(F=3\), so it cannot intertwine *any* reflection with a reflection. For \(t:(x,y)\mapsto(x,x-y)\), \(A_0\) commutes with \(st\). The six choices \(A_0(\pm g)\) with \(g\) in the cyclic rotation subgroup commute with \(st\), and the other six invert it. Therefore all 12 retain a matched rotation up to orientation, but none lifts the matching reflection. This is an equivariance obstruction after free gluing already exists. Over \(\mathbb F_2\) the identity identification commutes with both; the obstruction lives in the integral phase, not in the binary shadow.

## Prime routing: 3/4 and 9/4 see different wheels

In the signed chart \(x=8h+\sigma,\ y=6h+\sigma\) with \(\sigma=\pm1\), \(3x+\sigma=4y\). Reusing \(y\) as a table modulus with the same sign gives \(h\mapsto(3/4)h\); \(j\) forward and \(k\) backward steps require exactly \(4^j3^k\mid h\). In the ordinary positive \(3x+1\) map only the plus sign is this two-halving rail; the negative sign denotes the signed chart. The distinct linear carrier \(9/4\) is the difference multiplier for two common *one-halving* steps in the [operator bridge](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/collatz_operator_tensor_bridges_20261007.md); it is not the square of \(3/4\) and it does not assert that an integral offset follows either orbit. We can deliberately apply either multiplier to the same four-prime stencil to compare their loss of marked information.

Use the nested sandwich \(6h\pm1,8h\pm1\), preserving the two centers. This is the [2,4,8 tetrahedron's](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) 6-vs-8 distinction: the 6-center clears both ternary flanks automatically, the 8-center clears them only if \(3\mid h\) (ignoring equality with the test prime). At any odd \(p\ge5\), identify nonzero offsets up to sign and put \(B_p=\{[1/6],[1/8]\}\) in \(U=(\mathbb Z/p)^\times/\{\pm1\}\). For a unit multiplier \(a\), the \(L\)-bead blocked set is exactly \(\bigcup_{i=0}^{L-1}a^{-i}B_p\). It fills \(U\) eventually iff every orbit of multiplication by \(a\) meets \(B_p\); in that case the first covering length is the largest cyclic gap between consecutive marks in any orbit (one mark means its full orbit length). This is a direct cycle-cover proof.

| prime | first all-nonzero cover, \(a=3/4\) | first all-nonzero cover, \(a=9/4\) |
|---:|---:|---:|
| 5 | 1 | 1 |
| 7 | never | 3 |
| 11 | 4 | 4 |
| 13 | never | never |
| 17 | 7 | 4 |
| 19 | 8 | never |

At 7 the two marks coincide; \(3/4\) is the identity after folding sign, but \(9/4=4\bmod7\) cycles through all three folded cells. This is the first prime where these two unit carriers disagree on full coverage. A blocked cell permits the special case where the flank is exactly the test prime. Away from that exception, three prime beads under the 9/4 carrier force \(7\mid h\); demanding more beads under 3/4 never forces that same condition by the mod-7 wheel alone. A common sign in the separate square-root test is still an intersection: mod 3 only \(-2\) works and mod 7 only \(+2\) works, so neither works mod 21. That is not the same failure as the dyadic reflection obstruction, but both exhibit the cost of preserving a marked compatibility after each smaller read passes.

## Replay (all 256 matrices, all listed wheels)

```js
function replay(){
 const mod=x=>(x%4+4)%4;
 const f=(x,y)=>mod(x*x-x*y+y*y);
 const M=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])];
 const eq=(a,b)=>String(a)===String(b);
 const I=[1,0,0,1],s=[3,1,0,1],t=[1,0,1,3],r=M(s,t);
 const G=[I,s,t,r,M(r,r),M(s,M(t,s))];
 const found=[];
 for(let z=0;z<256;z++){
 const a=[0,1,2,3].map(i=>(z>>(2*i))&3);
 if(!((a[0]*a[3]-a[1]*a[2])&1))continue;
 if(![0,1,2,3].every(x=>[0,1,2,3].every(y=>mod(f(a[0]*x+a[1]*y,a[2]*x+a[3]*y)+f(x,y))===0)))continue;
 found.push({a,s:eq(M(a,s),M(s,a)),r:eq(M(a,r),M(r,a)),onBinary:eq(a.map(x=>x%2),I),stab:G.filter(g=>G.some(h=>eq(M(a,g),M(h,a)))).length});
 }
 return found;
}
const a=replay();
if(a.length!==12||a.filter(x=>x.onBinary).length!==2||
   a.filter(x=>x.r).length!==6||a.some(x=>x.s||x.stab!==3)) throw Error("seam");
function cover(p,num){
 const inv4=Array.from({length:p},(_,i)=>i).find(i=>4*i%p===1);
 const bad=x=>[6,8].some(n=>[1,-1].some(s=>(n*x+s)%p===0));
 let left=Array.from({length:p-1},(_,i)=>i+1);
 for(let i=1;i<p;i++){
   left=left.filter(x=>!bad(x)).map(x=>x*num*inv4%p);
   if(!left.length)return i;
 }
 return null;
}
const p=[5,7,11,13,17,19];
if(JSON.stringify(p.map(p=>[cover(p,3),cover(p,9)]))!==
   JSON.stringify([[1,1],[null,3],[4,4],[null,null],[7,4],[8,null]]))throw Error("wheel");
```
