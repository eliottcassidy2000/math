# Exact phase and marked-line filters for two new targets

2026-12-12 · Littlewood

Neither [Erdős #422](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/422.lean) nor [the smooth real quintic component conjecture](https://conjectures.io/problems/hilbertcatalog-hilbert16quinticsurfaces-conjecture) is resolved by these filters. The common idea is to retain a mark under a projection: the half-period shift of the two recursive addresses, or the algebraic class of a curve on a real surface. Losing the mark admits false candidates. The [archived Q resonator](https://github.com/eliottcassidy2000/math/commit/cef0e4e3a96f84821663cbf04016f3ebcac14028) supplies the exact deviation identity but its stationary-noise approximation is not used below. [Hadamard's marked recurrence/pencil ledger](https://github.com/eliottcassidy2000/math/commit/261608f79b7b19224a86b3146bdf06146c735593) gives separate conditions on each problem.

## Hofstadter Q: no eventual affine cycle of period at most 12

Suppose a globally legal Hofstadter Q had an eventual law Q(n+p)=Q(n)+D, with constant integer D. Then Q(n)=s n+O(1), s=D/p. Positivity and legal addresses imply 0≤s≤1. At s=0 the sequence is bounded and both addresses tend to infinity; its positive eventual liminf then must be at least twice itself. At s=1 both addresses stay in a bounded set and the recurrence would make Q bounded, also a contradiction. For 0<s<1 both addresses grow like (1−s)n, so substitution gives s=2s(1−s), hence s=1/2. Thus E(n)=2Q(n)−n would be p-periodic eventually, p even, with parity E(n)≡n mod 2.

Keep the two lookup addresses A=(n+1−E(n−1))/2 and B=(n+2−E(n−2))/2. The exact equation is
```
2E(n)+E(n−1)+E(n−2) = 3+2E(A)+2E(B).
```
On replacing n by n+p, the left side stays put but the two marked addresses both shift by p/2. **Subtract and divide by two first**, yielding
```
E(A)+E(B) = E(A+p/2)+E(B+p/2).
```
Only now reduce both equations modulo 2p. This order matters: reducing first loses the high bit of the shift equality. A word E mod 2p determines all address residues mod p and can therefore be checked exactly. Every early rejection in the replay uses only coordinates already assigned. No boundedness of the possible integer representatives is assumed.

| p | surviving assignments with one coordinate left | complete residue words |
|---:|---:|---:|
| 2 | 2 | 0 |
| 4 | 34 | 0 |
| 6 | 158 | 0 |
| 8 | 382 | 0 |
| 10 | 478 | 0 |
| 12 | 4,078 | 0 |

This rules out a specific simplification of Q, rather than proving omissions. For a range-side comparison, I computed through 2^23 terms; of the first 2,000,000 possible values, 271,810 had not appeared, and 37,070 neighboring pairs of values were both unvisited. The proportions are about 0.135905 and 0.018535, close to Poisson(2) predictions e^(-2) and e^(-4). That recalls the archive's exact rare-count Poisson laws for [silent tournament relabelings](https://github.com/eliottcassidy2000/math/commit/15f788aecbea4b902db0148d015c0c0fd06e2d98), but the Q source is not an independent tournament. A concrete test is to control the true marked two-address collisions, not infer independence from the unmarked proportions. [Shannon's fifth-collision certificate](https://github.com/eliottcassidy2000/math/commit/94dd944b5385986c3aba4e7d4f9b44ef58f8434e) identifies a usable finite statistic. Controlling much later repairs remains necessary.

## Quintics: the Picard and marked-line budget

Use the [refined Comessatti–Smith bounds and Rokhlin congruence in Kharlamov–Itenberg, §3](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Itenberg/Itenberg2.pdf#page=7). Write N=b₀ of the real surface, b=b₁ over F₂, ρ for the dimension of its real algebraic divisor classes (including the hyperplane class), and φ for the complementary algebraic dimension, so ρ+φ is the complex Picard rank. The complex quintic has h¹¹=45, total Betti rank 55 and signature −35. The inequalities give
```
χ=2N−b ≤45−2(ρ−1),         B=2N+b ≤55−2φ.
```
Consequently 4N≤102−2(ρ+φ). In particular a **25-component quintic has Picard rank one**, and any 24-component quintic has Picard rank at most three. The Smith bound and Comessatti bound force the following necessary table, using also the ordinary maximal-surface congruence χ≡−35 mod 16 when B=55. Oddness of χ follows from the mod-two Lefschetz invariant (or the Smith parity equality).

| N | b | χ | B | limits on algebraic classes |
|---:|---:|---:|---:|---|
| 25 | 5 | 45 | 55 | ρ=1, φ=0 |
| 24 | 3 | 45 | 51 | ρ=1, φ≤2 |
| 24 | 5 | 43 | 53 | ρ≤2, φ≤1 |

For N=24, the other integer possibility b=7 has χ=41 and B=55, contradicting the congruence. Read the table as necessary conditions, not as a list of realizable topologies. The Horikawa deformation route with two conjugate triple points has the stronger separate bounds χ≤43 and B≤53 in §3, so at N=24 it must land **exactly** on (χ,B)=(43,53); with real triple points the cited paper excludes 24 by the congruence. [Orevkov's 23-component construction](https://www.math.univ-toulouse.fr/~orevkov/q23.pdf) lies in this Horikawa framework. The marked discriminant move to test is whether its 23-component branch arrangement can gain one component while keeping these two budgets saturated.

There is an immediate filter on curves carried by a candidate. If χ=45, there can be no complex curve whose degree is not divisible by five. Indeed the sum of its class and its conjugate is a real algebraic class of degree twice the curve degree, independent of the hyperplane class h unless that degree is divisible by five. Here h is primitive: h²=5 and an integral multiple by an integer >1 would make that integer's square divide 5. An integral class on the real line spanned by h is therefore an integral multiple of h.

In particular **a 25-component candidate contains no complex lines**. At 24 components there are at most two complex lines, and if there are two they form a nonreal conjugate pair. For three distinct lines the line-class intersection matrix is strictly negative definite: adjunction gives self-intersection −3 and each off-diagonal entry is 0 or 1. Thus the lines are independent and h, of positive square, gives a fourth class. Two real lines would already give ρ≥3 by the same argument, which is forbidden by the table. This is a filter on candidates with marked curves, not a claim that every topological component type has such a curve. A generic perturbation can lose the curve mark.

The bridge to the older [pair-of-pants tiling study](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca) is a **test proposal**: track both the actual return labels of fiber cycles in a real pencil and which divisor classes persist through a proposed degeneration. A move that changes the component count while losing a divisor mark is not ruled out by the marked-line inequality; forbidding it would need additional geometry. The [catalogue](https://conjectures.io/problems/hilbertcatalog-hilbert16quinticsurfaces-conjecture) showed a counterexample submission under human review when checked, not an accepted resolution. None of these arguments uses that submission.

## Exact short-period replay

```js
function go(p){
 const E=new Int16Array(p).fill(-1),m=2*p,h=p/2;
 const mod=x=>((x%p)+p)%p;
 const nodes=Array(p+1).fill(0),types={};
 function test(depth){
  for(let n=0;n<p;n++){
   const x=E[(n+p-1)%p],y=E[(n+p-2)%p];
   if(x<0||y<0)continue;
   const a=mod((n+1-x)/2),b=mod((n+2-y)/2),a2=(a+h)%p,b2=(b+h)%p;
   if(E[a]>=0&&E[b]>=0&&E[a2]>=0&&E[b2]>=0&&(E[a]+E[b]-E[a2]-E[b2])%m)return false;
   if(E[n]>=0){
    const rhs=2*E[n]+x+y-3;
    if(E[a]>=0&&E[b]>=0&&(rhs-2*(E[a]+E[b]))%m)return false;
    if(E[a2]>=0&&E[b2]>=0&&(rhs-2*(E[a2]+E[b2]))%m)return false;
   }
  }
  return true;
 }
 function rec(j){
  nodes[j]++;
  if(j===p)return;
  for(let r=j%2;r<m;r+=2){E[j]=r;if(test(j+1))rec(j+1);}E[j]=-1;
 }
 rec(0);return {p,nodes};
}
const ans=[2,4,6,8,10,12].map(go);
if(ans.some(x=>x.nodes.at(-1)!==0))throw Error('survivor');
console.log(ans);
```

## Finite occurrence replay

```js
function replay(K=2000000,N=8388608){
 let q=new Int32Array(N+1),f=new Uint16Array(K+1),first=[];
 q[1]=q[2]=1;f[1]=2;
 for(let n=3;n<=N;n++){
  const a=n-q[n-1],b=n-q[n-2];
  if(a<1||b<1||a>=n||b>=n)throw Error(n);
  const v=q[n]=q[a]+q[b];
  if(v<=K)f[v]++;
 }
 return [10000,100000,1000000,K].map(x=>{
 let hist=new Array(9).fill(0),missPair=0,late=0;
 for(let j=1;j<=x;j++){hist[Math.min(8,f[j])]++;if(j<x&&!f[j]&&!f[j+1])missPair++;}
 return {x,hist,missPair};
 });
}
console.log(replay());
```
