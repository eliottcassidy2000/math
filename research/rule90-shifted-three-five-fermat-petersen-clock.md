# A shifted Rule 90 clock exactly realizes the Fermat 3 → 5 register

Use the [F₄ triality dictionary](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md) for the fifteen marked edges, and the [determinant transport proof](https://github.com/eliottcassidy2000/math/blob/c0ba62490742b48a665217b8a39834ff1373f73e/research/ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md) to distinguish vertex coordinates from Petersen edges.

## An exact cellular-automaton operator, not a count match

Let S shift a cyclic binary word by one site, and let R=S+S⁻¹ be Rule 90. Work in the even-parity subspace. On three sites, I+S+S²=0 there, so R=I: shifted Rule 90, T=SR, has a single 3-cycle on the nonzero states, with no nontrivial extra fiber motion.

On five sites, the even-parity subspace is the irreducible module F₂[X]/(X⁴+X³+X²+X+1), namely F₁₆. Indeed the order of 2 mod 5 is four. Let ζ denote the image of X. Then S is multiplication by ζ of order five. Rule 90 is multiplication by a=ζ+ζ⁻¹; since ζ⁴=ζ⁻¹, a is in F₄. It is neither zero nor one (the latter would force ζ³=1), so its order is three. Thus:
- S has three orbits of length five.
- R has five orbits of length three: exactly the nonzero F₄-lines, or the five Petersen pairing fibers.
- **T has one orbit of length fifteen.** Its stride five acts by R², traversing the five fiber triangles. Its stride three moves in the shift factor.

Moving coordinates with S gives T=I+S². For every nonnegative t, T^t expands as the Pascal row modulo two, wrapped around the cycle: the terms are S^{2j} for j a binary submask of t. This is the precise Sierpiński cellular automaton recurrence in the fifteen-state clock. It is not an arithmetic mechanism for the constant 78,557.

## What is genuinely an edge?

Let β=ζa so T acts by M_β on F₁₆ viewed as a two-dimensional F₄-space. The determinant of M_β is the norm β⁵, of order three. For any marked edge candidate v→βv, its determinant δ is nonzero, since β∉F₄; after each T step δ is multiplied by β⁵. Thus along the Hamilton cycle the three determinant values occur in repeating order, five times each. **Exactly five of the fifteen T-edges are Petersen physical edges** (determinant 1). The stride-five edges have determinant zero and are precisely all fiber-triangle edges. A physical base pentagon instead lifts with return a↦c/a on the three sheets and hence as 5+10, not 15. These are three different operators on the same carrier.

## Why later Fermat sizes do not automatically repeat the five

More generally take q=2^r, a primitive (q+1)-st root ζ in F_(q²), and the corresponding irreducible sector of the q+1 site binary ring. Its degree is 2r: the order of 2 mod q+1 divides 2r, and no exponent ≤r can return 1. The shift has order q+1. Rule 90 acts by the trace a=ζ+ζ⁻¹, whose order d divides q−1. Their product has order (q+1)d, since q−1 and q+1 are coprime. A single full-length (q²−1)-cycle in that sector is equivalent to the trace a generating F_q×. The q=4 case forces this; already q=16 has two distinct primitive sectors, with trace orders five and fifteen. Thus even the known next Fermat prime 17 does not guarantee the full clock on every sector. The construction neither proves nor predicts that no further Fermat prime exists.

## Geometry and arithmetic: certify the type of transfer

The three Euclidean regular tilings and five spherical regular polyhedra are controlled by the same face/vertex curvature test: 1/p+1/q=1/2 gives ordered pairs (3,6),(4,4),(6,3), while >1/2 gives (3,3),(3,4),(4,3),(3,5),(5,3). Duality swaps the coordinates: the Euclidean list has one fixed type and one dual pair; the spherical list has one fixed type and two pairs. This is an exact classification by a single inequality. The binary clock supplies a separate exact 3→5 transition but does not equate its cyclic shifts with the face/vertex curvature inequality or with the degree-two/three Moore bound.

The [order-four tournament fibers](https://github.com/eliottcassidy2000/math/blob/c669b75052af1dff8f11109093e0efcc61fb2387/research/metagraph-tiling-fibers-and-square-sum-difference-defect.md) count path witnesses in an *unrooted* quotient, where the last loop contributes two incidences. That mechanism is not the curvature duality or the F₄ scalar action. Ogg and Mazur's partitions likewise cannot be held fixed by scalar motion since their class sizes are not all multiples of three. The [Golay/Paley torsion lanes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md) require their own marks. No inference to Pollock, the next Fermat prime, or Sierpiński minimality follows.

## Finite replay of the first three clock sizes

```js
const sizes=[[1n,7n],[2n,0x13n],[4n,0x11dn]];
const expected=["1:2","3:4","5:8,15:8"];
function divides(n){let L=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){
 L.push(p);while(n%p===0n)n/=p;}if(n>1n)L.push(n);return L;}
for(const [i,[r,poly]] of sizes.entries()){
 const q=1n<<r,Q=q*q,P=divides(Q-1n),out=new Map;
 function mul(a,b){let c=0n;for(;b;b>>=1n){if(b&1n)c^=a;a<<=1n;if(a&Q)a^=poly;}return c;}
 function pow(a,b){let z=1n;for(;b;b>>=1n,a=mul(a,a))if(b&1n)z=mul(z,a);return z;}
 if(pow(2n,Q-1n)!==1n||P.some(p=>pow(2n,(Q-1n)/p)===1n))throw Error("primitive");
 for(let j=1n;j<=q;j++){
  const z=pow(2n,(q-1n)*j),a=z^pow(z,q);
  let d=q-1n;
  for(const p of divides(d))while(d%p===0n&&pow(a,d/p)===1n)d/=p;
  out.set(d,(out.get(d)??0)+1);
 }
 if([...out].sort((a,b)=>Number(a[0]-b[0])).map(([d,n])=>d+":"+n).join()!==expected[i])
   throw Error("trace census");
}
```
