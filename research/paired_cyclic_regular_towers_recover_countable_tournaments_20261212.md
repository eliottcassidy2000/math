# Exactly regular odd towers retain continuum many distinct countable tournaments

The [regular-odd tower construction](https://github.com/eliottcassidy2000/math/blob/33021f77fbff1e342b569b458b847ac17f20a66a/05-knowledge/results/nemenyi_exact_odd_tower_generic_and_circular_limits_20261212.md) gives universal and circular limits. There is also a reversible subfamily, even with no marks in the limit: every countable tournament without a source or sink can be recovered from an intrinsic apex of an exactly balanced tower. Continuum many such limits have *identical* limiting densities of every fixed finite tournament.

## The two-port construction

Start with an arbitrary tournament A, finite or countable with enumerated vertices. Replace its vertex i by a pair x_i,y_i and add an apex o. Set o→x_i→y_i→o. If i→j in A, direct the comparisons between pairs by the four-cycle x_i→x_j→y_i→y_j→x_i. This is a concrete matrix-half dictionary: writing a_ij=±1 for the comparison in A, the block between ports is
```text
       x_j   y_j
x_i    a_ij −a_ij
y_i   −a_ij  a_ij
```
The induced tournament on o and the first k complete pairs has outdegree k at every vertex. Each other pair contributes one win per vertex, and each internal apex triangle contributes one. Adding just x_(k+1) before its partner gives a near-regular intermediate board: every old outdegree changes by zero or one, and the new vertex has k wins. The induced tournament on the outneighbors of o is A. The size 2k+1 is forced if the k base vertices must be the whole outneighborhood of an apex in a regular completion.

## Removing the marks loses nothing in this subfamily

Two vertices are *opposites* if their directions to every third vertex are complementary. Every x_i has y_i as an opposite. The apex is opposite to x_i precisely when i is a sink of A, and to y_i precisely when i is a source. Check this against both ports of any other pair; the comparison to the remaining port of the same pair has the correct sign as well.

If A has no source and no sink, the apex is the unique vertex with no opposite. Its outneighborhood canonically recovers the entire base. The paired port is also intrinsic once the apex is known: y_i is the unique opposite of x_i in the apex's inneighborhood that x_i beats. Indeed if x_i beats a different y_j, then j beats i in A, hence y_j beats y_i. But x_i also beats y_i, so x_i and y_j cannot be opposites. Consequently every isomorphism between two such doubled tournaments comes from a unique base isomorphism, and their automorphism groups are naturally the same. Without the source/sink assumption the apex may not be intrinsic: the doubled one-vertex tournament is a directed three-cycle, and every vertex has opposites.

## Continuum many different limits, identical finite densities

For each infinite binary sequence, take A to be an ordered sum of strong tournaments with sizes 3 and 5 according to the bits. Use a directed triangle and a five-vertex cyclic tournament as the two fixed pieces. All comparisons between different components point forward. There are no sources or sinks because each vertex has wins and losses inside its own component. The strongly connected components are exactly the displayed pieces, and the component order is the natural-number order. Distinct sequences give nonisomorphic base tournaments. By intrinsic apex recovery they give continuum many nonisomorphic unmarked limits of the balanced tower.

Nevertheless their first k base vertices differ from a fixed transitive enumeration in at most 2k arcs: changes are confined to blocks of size at most five and the sum of their binomial pair counts is at most 2k. The doubled prefixes thus differ from the doubled transitive reference in at most 8k arcs out of a quadratic total. For a fixed induced density on r sampled distinct vertices, the probability of touching a changed comparison is at most binom(r,2)·8k/binom(2k+1,2), which tends to zero. The reference has limiting densities, by conditioning on having distinct sampled pair indices and no apex and then using the relative order of the indices and the port bits. All continuum many limits have those same densities. In fact these are the finite densities of the uniform circular local order. Assign the two ports positions t/2 and (t+1)/2 for independent uniform base coordinate t∈[0,1], and orient clockwise distances below 1/2. For different t's the same-sign and opposite-sign comparisons are exactly those of the doubled transitive reference. Yet each binary-sequence limit has a directed triangle in the intrinsic apex's outneighborhood, so none is a local order. These are statements about a specified growth enumeration, not a claim that finite densities generally classify infinite tournaments.

## Matrix compression retains information the degree vector loses

Let A also denote the k-by-k skew ±1 adjacency. In orthonormal symmetric and antisymmetric pair coordinates, together with the apex, the doubled skew adjacency B is
```text
      [     0       0     √2 1ᵀ ]
B  =  [     0       0      −I   ]
      [  −√2 1      I      2A   ].
```
The antisymmetric compression is exactly 2A. The Schur complement gives
```text
det(λI−B)=λ det((λ²+1)I−2λA+2J),
```
where J is the all-ones k-by-k matrix. Compute first at λ≠0 and then as a polynomial identity. The norm of the off-block coupling is √(2k+1), since its rectangular block has squared Gram matrix I+2J. Thus 2‖A‖≤‖B‖≤2‖A‖+√(2k+1). Exact uniform degrees are compatible with retaining an arbitrary original skew operator on the correct ports; they do not enforce pseudorandomness or global descent.

## Exact regression

The replay checks all 1,099 labeled source boards of orders 1 through 5, including all prefix degrees, both source/sink boundary tests, and unique partner decoding relative to the apex.

```js
function check(n,b){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){A[i][j]=b>>k&1?1:-1;A[j][i]=-A[i][j];}
 const N=2*n+1,B=Array.from({length:N},()=>Array(N).fill(0));
 function arc(i,j,s){B[i][j]=s;B[j][i]=-s;}
 const x=i=>2*i+1,y=i=>2*i+2;
 for(let i=0;i<n;i++){arc(0,x(i),1);arc(0,y(i),-1);arc(x(i),y(i),1);
 for(let j=i+1;j<n;j++){arc(x(i),x(j),A[i][j]);arc(x(i),y(j),-A[i][j]);arc(y(i),x(j),-A[i][j]);arc(y(i),y(j),A[i][j]);}}
 const anti=(u,v)=>u!==v&&B[u].every((s,w)=>w===u||w===v||s===-B[v][w]);
 for(let m=1;m<=N;m++){
   const d=B.slice(0,m).map(r=>r.slice(0,m).filter(t=>t===1).length);
   if(Math.max(...d)-Math.min(...d)>(m%2?0:1))throw Error("degree");
 }
 for(let i=0;i<n;i++) {
   const ys=Array.from({length:n},(_,j)=>y(j)).filter(t=>B[x(i)][t]===1&&anti(x(i),t));
   if(ys.length!==1||ys[0]!==y(i))throw Error("pair decoding");
   if(anti(0,x(i))!==A[i].every((s,j)=>i===j||s===-1))throw Error("sink");
   if(anti(0,y(i))!==A[i].every((s,j)=>i===j||s===1))throw Error("source");
 }
}
let cases=0;for(let n=1;n<=5;n++)for(let b=0;b<(1<<(n*(n-1)/2));b++){check(n,b);cases++;}
console.log({cases});
```
