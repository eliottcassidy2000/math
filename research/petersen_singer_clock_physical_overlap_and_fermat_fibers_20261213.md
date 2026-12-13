# The 15-cycle, five triangles, and the determinant color that gets lost

Start in [curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality), [Fermat/Bott clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock) and [Petersen triality](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md). The independent [Singer determinant register](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/04-computation/lrc_singer_heisenberg_pointed_carrier_thm3234.py) records why a primitive full clock need not preserve a local form. This note makes the loss quantitative on the [physical determinant host](https://github.com/eliottcassidy2000/math/commit/c0ba62490742b48a665217b8a39834ff1373f73e).

## One carrier, three shifts, separate adjacency

Let q be an even prime power, identify V=F_(q²) with a two-dimensional space over F_q and choose a generator g of its multiplicative group. Write T for multiplication by g, and choose any nonzero determinant form. Physical adjacency is det(v,w)=1.

- T moves through all q²−1 nonzero vectors in one cycle, projecting to the same (q+1)-cycle of projective lines q−1 times.
- T^(q+1) is primitive scalar multiplication in F_q. It gives q+1 cycles of length q−1, within the projective fibers. At q=4 this is exactly five pairing triangles, not a new physical line-graph adjacency.
- T^(q−1) has determinant one and gives q−1 cycles of length q+1. One and only one is wholly physical: the determinant of a step is constant on each such orbit and rescaling v multiplies it by the square of the scalar. The scalars act freely on the set of orbits because gcd(q−1,q+1)=1, and squaring permutes the scalars. At q=4 this is three five-cycles, just one of which is wholly physical.

**Sharp loss for the full clock.** The determinant of a Singer step from v_i=T^i v_0 is det(T)^i det(v_0,Tv_0), with det(T)=Norm(g)=g^(q+1) of exact order q−1. The initial determinant is nonzero because g is not a scalar. Thus exactly q+1 of the q²−1 full-cycle edges are physical. In fact for any single edge of the projected cycle, its q−1 occurrences in the full cycle have *every* nonzero determinant once: their positions are spaced by q+1, coprime to q−1. Even choosing a separate nonzero determinant value for each base edge cannot rescue more than q+1 edges. At q=4 the 15-cycle and the five triangles really are fifth-step relatives, but at least ten of the 15 one-step edges are nonphysical. Compare the genuine fixed physical pentagon lift, which splits 5+10 by its odd-walk reflection.

## Sharp comparison with a different physical Hamilton cycle

Over F4 write 2 for ω with ω²=ω+1. In the basis (1,g), g²=g+ω, so T(a,b)=(ωb,a+b); the polynomial is irreducible and the norm of g has order 3, so g is primitive. Number the vectors T^i(1,0) by i=0,...,14. The physical edges of the one-step clock are (0,1),(3,4),(6,7),(9,10),(12,13). A wholly physical Hamilton cycle retaining all five is
```
0,1,4,3,7,6,8,14,5,12,13,10,9,11,2,0.
```
Its projective labels are i mod 5, so it does not lift one fixed five-cycle repeatedly. Enumerating undirected physical Hamilton cycles with vertex 0 first and its smaller neighbor second gives overlap counts (0,45,30,60,10,15) for common-edge counts 0 through 5. Thus the sharp ten-replacement bound holds even when the destination is required to be a physical Hamilton cycle. This tests the actual edge geometry, not just the number fifteen.

## Which 3-to-5 comparison is literal?

At q=4 the projective count 5 = 4+1 is the first nontrivial even-field enlargement of the q=2 projective count 3. It also equals the first Pythagorean hypotenuse for the standard seed (3,4,5). These are exact counts but do not prove a graph identification: the Moore degree is a vertex valency, and the three Euclidean tilings and five Platonic solids arise from the zero and positive sign of 1/p+1/r−1/2 for Schläfli parameters p,r≥3. This is a separate curvature test, not the norm or adjacency test. Likewise, q=2^d has q+1 prime only if d is a power of two: an odd divisor e>1 of d makes 2^d+1 divisible by 2^(d/e)+1. The projective and determinant construction works just as well when q+1 is composite, so it supplies no reason to exclude a sixth Fermat prime. The candidate F5 is known composite; whether any Fermat number after it is prime is open. See the [Fermat/Bott archive](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock). The exact 2-rank and Ogg coloring drifts in the triality source remain diagnostics of labels, not extra physically preserved edges.

## Finite replay

```js
const mul=(a,b)=>{let t=0;while(b){if(b&1)t^=a;b>>=1;a<<=1;if(a&4)a^=7;}return t};
const V=[[1,0]];
for(let i=1;i<15;i++){const [a,b]=V.at(-1);V.push([mul(2,b),a^b]);}
const D=(i,j)=>mul(V[i][0],V[j][1])^mul(V[i][1],V[j][0]);
const key=(i,j)=>[Math.min(i,j),Math.max(i,j)].join(":");
const K=new Set(V.flatMap((_,i)=>D(i,(i+1)%15)===1?[key(i,(i+1)%15)]:[]));
const hist=Array(6).fill(0);
function go(s,M,c){
 const i=s.at(-1);
 if(s.length===15){if(D(i,0)===1&&s[1]<i)hist[c+K.has(key(i,0))]++;return;}
 for(let j=1;j<15;j++)if(!(M>>j&1)&&D(i,j)===1)
  go([...s,j],M|1<<j,c+K.has(key(i,j)));
}
go([0],1,0);
if(hist.join()!=="0,45,30,60,10,15")throw Error(hist);
const z=[0,1,4,3,7,6,8,14,5,12,13,10,9,11,2];
if(z.some((v,i)=>D(v,z[(i+1)%15])!==1)||z.filter((v,i)=>K.has(key(v,z[(i+1)%15]))).length!==5)throw Error("witness");
```
