# Distinct elliptic triple lines recover the affine symmetry, and one ordinary Aut rung is exact

This is a finite comparison inspired by [Feng, Arithmetic Tensor Geometry, §§1 and 3](https://arxiv.org/pdf/2612.21913v1), where different share registers can have different prices even on the same underlying variables. Here keeping **distinct collinear triples** alongside a tournament gives an intrinsic automorphism group, an exact next ordinary automorphism group, and a simple communication separation. None is a claim about the global Tate or BSD proofs or about algebraic automorphisms of the whole curve.

## Distinct triples: exactly the affine maps with 3-torsion translations

Let G be a finite abelian group of odd order n, and H(G) the 3-uniform hypergraph with distinct x,y,z joined when x+y+z=0. For a subgroup of a smooth plane cubic with flex origin this is ordinary collinearity of distinct points; see [MIT's elliptic group-law notes](https://live.ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec02.pdf). The following argument uses just the incidence data and ignores tangent multiplicities.

For n≥13 every hypergraph automorphism is x↦Lx+b with L∈Aut(G), b∈G[3]. For a fixed h let Dₕ(x)=f(x+h)−f(x). Comparing the two triples (x+h,y,−x−y−h) and (x,y+h,−x−y−h) gives Dₕ(x)=Dₕ(y) whenever both triples have distinct entries. For fixed x and h their six possible collisions each rule out at most one y (doubling is invertible), so two given x values have a common admissible y if n>12. Thus Dₕ is constant, making f−f(0) additive. Any one edge then gives 3f(0)=0, and the converse follows by substitution.

There is an intrinsic origin/translation distinction without any choice of frame: the degree of x is (n−1)/2 at 3x=0 and (n−3)/2 otherwise. Unordered pairs summing to −x exclude the unique equal pair; exactly one remaining pair contains x unless 3x=0. Thus the unmarked incidence determines the 3-torsion set, and picks out the origin alone when 3 is prime to n.

The tiny-order check has genuine failures: for the cyclic groups of order 5, 7, 9 the distinct-triple automorphism orders are 8, 12, 36 instead of the affine 4, 6, 18. At order 11 and on C₃² the expected orders 10 and 432 do hold. Replay enumerates only degree-preserving bijections consistent with the completed edges; a permutation taking edges into edges necessarily takes them onto edges.
```js

function count(ds){
 let pts=[[]];for(let d of ds)pts=pts.flatMap(x=>Array.from({length:d},(_,i)=>x.concat(i)));
 const n=pts.length,ix=new Map(pts.map((p,i)=>[p.join(),i])),edges=[],D=Array(n).fill(0),H=new Set;
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
  const z=ix.get(pts[x].map((v,i)=>(2*ds[i]-v-pts[y][i])%ds[i]).join());
  if(z>y){edges.push([x,y,z]);H.add(1<<x|1<<y|1<<z);D[x]++;D[y]++;D[z]++;}
 }
 const a=Array(n).fill(-1);let c=0;
 function visit(i,U){if(i===n){c++;return;}
  for(let z=0;z<n;z++)if(!(U>>z&1)&&D[i]===D[z]&&edges.every(([x,y,w])=>w!==i||H.has(1<<a[x]|1<<a[y]|1<<z))){a[i]=z;visit(i+1,U|1<<z);}
 }
 visit(0,0);return [edges.length,c];
}

const got=[[1],[3],[5],[7],[9],[3,3],[11]].map(a=>count(a)[1]);
if(got.join()!=="1,6,8,12,36,432,10")throw Error("small cases");
```

## Two-coordinate tournament: an exact next ordinary group

Take G=Fₚ², p≡3 mod 4, p≥7, for example an abstract full odd-prime torsion subgroup over an algebraically closed field of characteristic coprime to p. Orient a difference (x,y) by the sign of the quadratic character of its first nonzero coordinate. This is a tournament since −1 is a nonsquare. Denote by K the automorphism group of **both** the tournament and H(G). The hypergraph forces maps to be linear. The vertical line is intrinsic to any linear automorphism of the difference rule: it is the unique line whose nonzero cosets (cosets other than the line itself) are monochromatic. A nonvertical coset sweeps the entire first coordinate and contains both signs. Consequently K consists exactly of lower triangular matrices whose two diagonal elements are nonzero squares, with arbitrary lower off-diagonal. The converse is immediate. If m=(p−1)/2 and F=Cₚ⋊Cₘ uses the faithful square-scalar action, then
```
K ≅ F × Cₘ,
Aut(K) ≅ AGL(1,p) × Hol(Cₘ).
```
For the first decomposition split off scalar matrices; the residual diagonal ratio acts faithfully on the lower unipotent group. For the second, Z(K)=Cₘ is characteristic and K/Z(K)=F. In F, the order-p subgroup is characteristic, and any automorphism fixes the quotient Cₘ because its faithful action on Cₚ must be unchanged by conjugation in the abelian Aut(Cₚ). Thus an automorphism of F scales Cₚ arbitrarily and twists the chosen Cₘ generator by any p-translation: Aut(F)=AGL(1,p); it acts trivially on F_ab=Cₘ. An automorphism of K can additionally apply any automorphism of its center and any homomorphism F_ab→Cₘ as a central shear. There are no other factors, since the center and quotient must be preserved. The shear and center automorphisms compose as Hol(Cₘ)=Cₘ⋊Aut(Cₘ), independently of Aut(F).

Forgetting the triple register admits independent translations of y over each fixed x, including non-affine choices. Conversely, forgetting the tournament leaves all GL₂(Fₚ) symmetries of the incidence. The two registers therefore cut down symmetry in different directions. K and its ordinary abstract automorphism group should not be confused with the projective automorphism group of a plane cubic.

## A tensor budget the one-cut ranks don't see

The 0/1 tensor of ordered distinct triples has M=n²−3n+2|G[3]| ones: each of three equality conditions removes n ordered zero-sum triples, and every pairwise equality intersection is the same 3-torsion diagonal. Every single-party flattening has rank n for n≥5, since its n rows have nonempty disjoint supports. But a nonempty Cartesian box consisting only of ones must be a singleton: after fixing any two entries the third is forced. This also holds after taking k independent inputs. Therefore every deterministic blackboard protocol with answer determined by the transcript requires at least ceil(k log₂ M) worst-case bits (all accepting transcript boxes are singletons); sending two full input strings and returning one bit uses at most 2ceil(k log₂ n)+1. This is a support/communication separation of nearly a factor of two in log n versus the single-cut rank clock, not a lower bound on general tensor restriction or a proof of the geometric conjectures.
