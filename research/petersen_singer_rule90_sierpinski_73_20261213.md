# Three marked clocks on the Petersen fifteen and the 78,557 wheel

Begin with [curvature/duality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality), [Petersen/torsion](../05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md), the [physical determinant atlas](https://github.com/eliottcassidy2000/math/blob/c0ba62490742b48a665217b8a39834ff1373f73e/research/ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md), and [the exact 78,557 cover](../05-knowledge/results/shannon_sierpinski_cover_rigidity_78557_20261213.md).

## A cycle can use Petersen edges, but not by repeating one pentagon

On the nonzero vectors of F4², the physical graph det(u,v)=1 is the Petersen line graph. The five scalar orbits of F4* are the five fiber triangles in the augmented host, but none of their edges is physical. Identify the 15 vectors with F16*. Multiplication by a generator g gives a 15-cycle, and g^5 gives exactly the fiber triangles. For that *particular* 15-cycle, exactly **five** consecutive pairs have determinant one: det(z,gz)=N_(16/4)(z) det(1,g), because multiplication by z is an F4-linear map with determinant its norm. The norm is onto F4* with three fibers of size 5. Thus a cyclic shift and the physical transition share only a third of their edges, despite the exact correspondence on the points.

A Hamilton cycle can nonetheless use only physical edges; it must change its route through the five base fibers. Exhaustive replay finds 160 unoriented cycles, with 120 using eight distinct base edges and 40 using nine; none uses only five. A fixed pentagon of physical matchings has return a↦c/a, separating its lift into lengths 5 and 10, not 15. Direct replay:
```js
const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4)a^=7}return r};
const V=[[1,0],[0,1],[1,1],[2,1],[3,1]].flatMap(p=>[1,2,3].map(t=>p.map(x=>mul(t,x))));
const adj=(u,v)=>(mul(V[u][0],V[v][1])^mul(V[u][1],V[v][0]))===1;
const H={};
function dfs(P,M){
 const u=P.at(-1);
 if(P.length===15){
  if(!adj(u,0)||u<P[1])return;
  const d=new Set(P.map((v,i)=>[v/3|0,P[(i+1)%15]/3|0].sort().join())).size;
  H[d]=(H[d]??0)+1;return;
 }
 for(let v=1;v<15;v++)if(!(M>>v&1)&&adj(u,v))dfs([...P,v],M|1<<v);
}
dfs([0],1);
if(JSON.stringify(H)!=='{"8":120,"9":40}')throw Error(JSON.stringify(H));
```

## Sierpiński's exponent clock and the automaton's evolution clock

On the ring R_n=F2[t]/(t^n−1), Rule 90 is multiplication by f=t+t^−1. Its impulse from 1 forms the usual binary Pascal pattern under the coefficient read. In particular `f^(2^r)=t^(2^r)+t^(-2^r)`: over F2 the two routes through the middle cancel, rather than being suppressed by a change of geometry. For lengths 3,9,15,27,12,36,108 the impulse's (preperiod, period) is respectively (1,1),(1,7),(1,15),(1,511),(2,4),(2,28),(2,2044). The finite replay below is a proof of these exact cycle lengths, not an extrapolation.

The appearance of 73 in both clocks has an algebraic explanation. The order of 2 modulo 27 is 18 and 2^9=−1 mod 27. At a primitive 27th root z, z+z^−1 lies in F512, and has degree 9: fixing it permutes the two roots of X²+(z+z^−1)X+1. Thus the induced time multiplier has order divisible by 73, since it divides 511=7·73 and order dividing 7 would put it in F8. It has exact order 511: reducing the 73rd power modulo z^18+z^9+1 gives z³+z⁶+z^15≠1. On the number-theoretic side 73=2^9−1 divided by 7, and ord_73(2)=9. Therefore that same prime supplies the period-nine guard n=3 mod 9 in the 78,557 cover. The two loops are read in opposite directions; 9 is a multiplicative order modulo 73, whereas 73 is a factor of the time order above an order-27 spatial root.

The seven cover classes are (0 mod 2,1 mod 3,15 mod 18,1 mod 4,11 mod 12,27 mod 36,3 mod 9). Their least common address clock is 36. There are exactly 23 singly covered and 13 doubly covered phases. In particular the uniform one-bit reader is **OR**, not the parity XOR of the seven masks: XOR loses precisely those thirteen double witnesses. At phase 27 the lone witness is 37, of order 36. Both rules can be distinguished exactly on the same ring of 36 addresses: Rule 90 meanwhile has time period 28, not 36. Its fixed spatial modulus is not the time modulus. The same distinction occurs in the fiber graph: equal marks do not identify the permitted moves.

```js
const rows=[];
for(const n of [3,9,15,27,12,36,108]){
 let x=1n;const m=new Map(),N=BigInt(n),mask=(1n<<N)-1n;
 while(!m.has(x)){
  m.set(x,m.size);
  x=((x<<1n)&mask)^(x>>(N-1n))^(x>>1n)^((x&1n)<<(N-1n));
 }
 rows.push([n,m.get(x),m.size-m.get(x)]);
}
if(JSON.stringify(rows)!=='[[3,1,1],[9,1,7],[15,1,15],[27,1,511],[12,2,4],[36,2,28],[108,2,2044]]')throw Error(rows);
const C=[[0,2],[1,3],[15,18],[1,4],[11,12],[27,36],[3,9]];
const c=Array.from({length:36},(_,n)=>C.filter(([a,m])=>n%m===a).length);
if(c.filter(x=>x===1).length!==23 || c.filter(x=>x===2).length!==13)throw Error(c);
```

## What this does and does not identify

The torsion dictionary is exact: the 15 Petersen edges correspond to the unordered pairs of six projective geometric 5-torsion directions, with the five bypass packets of three. The Ogg partition is not stable under the transitive action on these marks, so the dictionary does not transport its 15 primes as a group-equivariant labeling. At tournament order four the rooted Hamilton-word fibers 1,1,1,5 again distinguish names from a merged statistic; their collapse is not the F4 scalar step. At curvature zero, square duality is fixed and triangle/hexagon pair; for positive curvature the tetrahedron is fixed and cube/octahedron and dodecahedron/icosahedron pair. That 1+2 to 1+2+2 is a literal geometry split, independent of whether a later Fermat number is prime. For applying these methods to Pollock, finite exact address coverage is a local condition, not prescribed positive summands at every absolute size. For Sierpiński, the covering proof and its phase multiplicities certify 78,557, not the primality of a term of each smaller unresolved candidate.
