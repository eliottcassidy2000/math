# The Pythagorean half-grid of the projective Moore comparison

Start with the archived [31/32 half-integer midpoint chart](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/THIRTY-ONE.md), the [staircase sum/difference axes](https://github.com/eliottcassidy2000/math/blob/536eea2ac430b1e9766359d1f20490a98d98c0e6/07-reflections/perpendicular-line-families.md), and [Euler's point–plane transport](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/research/euler-moore-projective-dual-orthogonal-transport.md). The integer midpoint criterion for two integer inputs is equality of their parities. Applying that criterion to the marked projective comparison gives an additional measurement, even on the sum-zero lattice where the transport itself has no two-primary defect.

Let W be the sum-zero integral point lattice of PG(3,7). Use a projective polarity only to name the planes, and put M(P,Q)=1 when the form pairs P with Q to zero. Its incidence rows have size 57 and meet in 8; consequently M is symmetric and M²=49I+8J. On W over Q, the transport T=M/7 is an orthogonal involution. Write a=(x+Tx)/2, b=(x−Tx)/2. Then a·b=0 and ||a||²+||b||²=||x||². Equivalently the two squared legs are (x·x ± x·Tx)/2. This is a vector Pythagorean triple, not a claim that all three Euclidean lengths are integers. The symmetry mark is the pair of eigenshores, not merely the total energy.

The test that a and b are integral is local at 7 and 2:
- At seven it is Mx≡0 modulo 7, since 2 is invertible. This is precisely Euler's 84-direction homogeneous-sextic test. The argument is independent of the chosen polarity.
- At two it is (I+M)x≡0 modulo 2, since 7 is a unit. Both doubled legs reduce to the same residual vector, so only one parity word is read. This is not the earlier constant-direction mod-eight test, which is zero on W. The tests are independent by CRT on the free lattice W.

The entire obstruction group W/(W∩ker(T−I) + W∩ker(T+I)) is therefore (Z/7)^84 ⊕ (Z/2)^r, where r is the binary rank of I+M on the sum-zero subspace. Exact elimination below gives r=175 for a symplectic polarity, and r=199 for either orthogonal polarity. These ranks concern the two *marked eigenshores*, not the abstract transport between point and plane lattices, which is unchanged by relabeling. None of the polarities used here is asserted to be a symmetry of the marked Moore exterior. The computation itself applies to PG(3,7) without assuming a degree-57 Moore graph.

Two checks on the ranks: (I+M)²=0 modulo 2, so r≤floor(399/2)=199. In the symplectic case tr(T|W)=(400−57)/7=49, so the rational negative eigenshore has dimension 175. Reduction of the integral matrix I−T at two cannot have higher rank. Both bounds are attained in their respective cases.

A small half-step example: take two distinct nonorthogonal symplectic points P,Q, and x=7(e_P−e_Q). The transported x is integral and sum-zero. The squared legs and hypotenuse read (56,42,98). The two incidence rows differ at 98 sites, including P and Q. The original difference toggles those two sites, so each leg has exactly 96 half-integer coordinates. An orthogonal pair instead gives (49,49,98) and 100 half-integer coordinates: both original sites were outside the row difference. This is the same midpoint parity operation as for consecutive naturals, but now a count of actual coordinates, rather than a numerical analogy.

## Exact replay (JavaScript)

The projective representatives have their first nonzero coordinate normalized to 1. Differences with the first basis vector generate W over F₂. Pivoting their images gives the ranks, with no numerical threshold.

```js
const rank = (q,B)=>{let P=[];for(let j=0;j<4;j++)for(let n=0;n<q**(3-j);n++){let v=[0,0,0,0];v[j]=1;let m=n;for(let i=j+1;i<4;i++){v[i]=m%q;m=Math.floor(m/q)}P.push(v)}
const C=P.map((u,i)=>P.reduce((res,v,j)=>((B(u,v)%q===0)!==(i===j))?res|(1n<<BigInt(j)):res,0n));
let piv={};let cols=[];for(let i=1;i<C.length;i++){let x=C[i]^C[0];while(x){let k=x.toString(2).length-1;if(piv[k])x^=piv[k];else{piv[k]=x;cols.push(i);break}}}
return [P.length, Object.keys(piv).length, P.reduce((s,v)=>s+(B(v,v)%q===0),0),C[0].toString(2).split('1').length-1,cols];};
const S = (u,v) => u[0]*v[1]-u[1]*v[0]+u[2]*v[3]-u[3]*v[2];
const O = d => (u,v) => u.reduce((s,t,i) => s+t*v[i]*(i===3?d:1),0);
for (const [B,r] of [[S,175],[O(1),199],[O(3),199]]) {
  const [n,actual]=rank(7,B);
  if(n!==400 || actual!==r) throw Error("rank mismatch");
}
```

See also the atlas [curvature and duality card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md): the graph, its dual, and the coordinate chart must remain distinct. Standard point–hyperplane design background: [Incidence-free sets and edge domination in incidence graphs](https://onlinelibrary.wiley.com/doi/10.1002/jcd.21925).
