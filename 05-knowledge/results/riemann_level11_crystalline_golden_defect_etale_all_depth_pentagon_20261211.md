# The level-11 golden return defect and the complete étale five-power orbit law

2026-12-11. There is a sharp distinction between two ways the level-11 curve can see a pentagon. A genuine crystalline Hodge orbit is never a pentagon. But in the mod-5 unipotent étale sector its five moving directions lift to **one cycle of length 5^k at every depth**. The fixed-direction fiber has a complete orbit law, controlled by one discriminant. None of this identifies the local crystalline Hodge line with an étale line at a different prime.

## 1. Crystalline: a putative fifth return forces the golden ratio

For a good prime p of E:y²+y=x³−x² write a=a_p. Use the actual Hodge line H, nonfixed by crystalline Frobenius as in the [level-11 chart](riemann_level11_commuting_frobenius_rank_obstruction_20261210.md). In the basis (v,φv) provided by a nonzero Hodge vector, let v_i=φ^i v and F=[[0,−p],[1,a]]. Set x=a²/p. For the ordered projective cross-ratio convention [0,1;2,3]=det(v₀,v₂)det(v₁,v₃)/(det(v₀,v₃)det(v₁,v₂)), direct Cayley–Hamilton iteration gives
- det(v₀,v₅)/det(v₀,v₁) = a⁴−3a²p+p² = p²(x²−3x+1).
- [0,1;2,3] = x/(x−1) when the four lines are distinct.

When x²−3x+1=0 the cross-ratio is (1±√5)/2, the two golden values in this ordering. Neither is obtained by the rational x=a²/p. Therefore not even the marked Hodge line alone has an exact fifth return. This obstruction uses the actual marked Frobenius iterate and not a comparison of matrices at two primes.

In fact the full crystalline projective period is easy to classify. The eigenvalues are distinct since a²=4p cannot hold over the integers. A nonfixed line has finite period exactly when the eigenvalue ratio ζ is a root of unity. Since 2+ζ+ζ⁻¹=x is rational, ζ can have order only 1,2,3,4,6. Order 1 is excluded, order 3 would require a²=p, order 4 requires p=2 and a=±2, and order 6 requires p=3 and a=±3. The exact counts give a₂=−2 and a₃=−1. Thus at p=2 the Hodge orbit has period four, at a=0 it has period two, and otherwise it is infinite.

This reproduces the rotational trace distinction behind [the geometric 3→5 comparison](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md), with explicit carriers. Face rotations of the triangular, square and hexagonal plane tilings have orders 3,4,6. The tetrahedron gives order 3; cube and octahedron supply order 4; dodecahedron and icosahedron supply order 5 and golden trace. These are different geometric symmetry data, not a mapping from three tilings onto five solids. In particular a rational trace/determinant on the Hodge carrier cannot supply the last rotational step.

## 2. Étale: projective depth controls the exact period

Let F now be an integral 5-adic Frobenius matrix at a good prime p≠5. More generally the next argument applies to any F∈GL₂(Z₅) with nonscalar unipotent *projective* reduction. Its trace a and determinant p are units with x=a²/p≡4 mod 5. Unlike in the crystalline calculation, the lines here are lines of T₅E; using the same characteristic polynomial at that prime does not identify the carriers.

Write F^n=A_n F+B_n I, using the Cayley–Hamilton coefficient recursion. For all positive n,
v₅(A_n)=v₅(n).
For n prime to five this follows by expanding the scalar-plus-square-zero reduction of F. At n=5, A₅=p²(x²−3x+1) and 4(x²−3x+1)=(2x−3)²−5. The square is divisible by 25, so v₅(A₅)=1 exactly; B₅=−p·a(a²−2p) is a unit. After scalar normalization F⁵ is I+5cF with c a unit. If a higher projective power is I+5^s cF, taking its fifth power replaces s by s+1 and retains a unit coefficient of F, since the other binomial terms are divisible by 5^(s+2). Raising to a prime-to-five power keeps s. The scalar normalizations are units throughout.

For a primitive line L with generator w define its defect depth d(L)=v₅(det(w,Fw)), allowing ∞. A change of primitive generator multiplies the determinant by a unit square. Then
period of L mod 5^k = 5^max(0,k−d(L)).
Indeed det(w,F^n w)=A_n det(w,Fw), and two primitive vectors over the local ring span the same line iff their determinant vanishes. The formula can use any lift of a finite-level line, since d truncated at k is well-defined.

Every moving line mod 5 has d=0. Hence its collective preimage, of size 5·5^(k−1), is a **single 5^k-cycle**, not 5^(k−1) independent pentagons. The five base points are the axes moved by a fifth-turn in the dodecahedron and icosahedron comparison; their two-subset disjointness graph is Petersen, with the [archived triples on distinct rails](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md#3-the-pentagonal-orbit-and-the-remembered-triples).

The long cycle also makes a literal cyclic graph cover if the base Petersen port rule is retained. Label its phases by i mod 5^k using successive Frobenius translates of one moving line. Use rail vertices A_i={i,i+1} and B_i={i+2,i+4}. Join A_i to A_(i±2), B_i to B_(i±1), and A_i to B_i. At k=1 these are precisely the disjoint-pair edges. For all k they give the generalized Petersen graph GP(5^k,2), with cyclic covering projection mod 5 of degree 5^(k−1), since the three neighbor ports reduce bijectively at each vertex. At k>1 one must keep the ports: joining all disjoint pairs of lifted positions would give a very different graph.

## 3. Every smaller cycle and its exact prime law

Write F=[[u,b],[c,w]] in a frame with its fixed mod-5 line in the affine chart (1,t), so b is a unit; set Δ=(u−w)²+4bc. Then
4b det((1,t),F(1,t)) = Δ−(2bt+u−w)².
Let N_s=# {z mod 5^s : z²=Δ mod 5^s}. The number of depth-k lines of defect at least s, for 1≤s≤k, is 5^(k−s)N_s. The complete depth-k cycle list is:
- one cycle of length 5^k (the moving fiber);
- N_s−N_(s+1)/5 cycles of length 5^(k−s), for 1≤s<k;
- N_k fixed lines.

The counts follow by subtracting successive defect layers and dividing by the common period. If ν=v₅(Δ), then N_s=5^floor(s/2) for s≤ν. For s>ν, N_s=2·5^(ν/2) when ν is even and the discriminant unit is a square, and zero otherwise. This follows by reducing the square equation after extraction of its forced power of 5 and applying simple-root lifting. The case Δ=0 is included by ν=∞.

For the actual level-11 curve use the [audited level-25 marked image](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md). In its pentagonal sector b is a unit, c is 0 mod 25, and u−w is 0 mod 5. Even after fixing the prime class mod 275 and the mod-25 frame data as there, c/25 is Haar in Z₅ independently of the other entries. Consequently Δ/25 is Haar. Conditional on that sector, ν=2+J with P(J=j)=4/5^(j+1), and the unit square probability is 1/2 independent of J. These are natural prime frequencies for any fixed depth by finite Chebotarev on the same image; the infinite exact-valution conditions also depend only on finite quotients for each indicated j.

For example at depth two the orbit list is always one 25-cycle and five fixed points. At depth three it is always one 125-cycle, together with (number of 5-cycles, number of fixed points) equal to (3,10), (5,0), or (4,5), with respective conditional probabilities 2/5, 2/5, 1/5. The total in the originally fixed direction is 25 in each case. This counts all lines, not only those reducing to the globally marked line modulo 25.

## Interpretation and replay

The geometric side uses actual fifth-turn symmetry on spherical axes; the étale side has an exact long cyclic lift and a discriminant-controlled stationary fiber; the crystalline side keeps H and φH as distinct marks and encodes a golden cross-ratio **obstruction**. These are compatible as a dictionary of what each observer retains, not as a strict pentagonal return on a common line. In an absolute-shtuka approach they provide a test against flattening the two kinds of mark; they neither construct nor obstruct absolute shtukas in general.

Replay: directly permute the primitive lines for ten matrices at each depth 1 through 6 and compare the full orbit counts with the square-congruence law. The matrices include discriminant valuations one and arbitrarily degenerate examples, beyond the actual curve's required valuation ≥2.

```js
const mod=(a,m)=>(a%m+m)%m;
function inv(x,m){
 let a=x,b=m,u=1,v=0;
 while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}
 if(a!==1)throw Error('unit');return mod(u,m);
}
function predicted(U,k){
 const N=[0];
 for(let s=1,m=5;s<=k;s++,m*=5){
  let c=0;for(let u=0;u<m;u++)if(mod(u*u-U,m)===0)c++;
  N.push(c);
 }
 const counts=Array(k+1).fill(0);
 counts[0]=N[k];counts[k]=1;
 for(let s=1;s<k;s++)counts[k-s]=N[s]-N[s+1]/5;
 return counts;
}
function direct(a,b,c,d,k){
 const m=5**k, Z=m+m/5,seen=new Uint8Array(Z),counts=Array(k+1).fill(0);
 function step(i){
  const [u,v]=i<m?[1,i]:[5*(i-m),1], x=mod(a*u+b*v,m),y=mod(c*u+d*v,m);
  return x%5?mod(y*inv(x,m),m):m+mod(x*inv(y,m),m)/5;
 }
 for(let i=0;i<Z;i++)if(!seen[i]){
  let w=i,n=0;do{seen[w]=1;w=step(w);n++}while(w!==i);
  let j=0;while(n%5===0){n/=5;j++}
  if(n!==1||j>k)throw Error('period');
  counts[j]++;
 }
 return counts;
}
let matches=0;
for(const F of [[1,1,0,1],[1,1,5,1],[1,1,25,1],[1,1,50,1],[1,1,125,1],
  [1,1,625,1],[1,1,1250,1],[6,2,25,11],[6,3,250,21],[11,4,125,1]]) {
 const [a,b,c,d]=F,U=(a-d)**2+4*b*c;
 for(let k=1;k<=6;k++){
  if(String(direct(...F,k))!==String(predicted(U,k)))throw Error([F,k]);
  matches++;
 }
}
console.log(matches);
```
