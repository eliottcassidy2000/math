# An inverse-square entropy gap for odd sliding clock layers

2026-12-11. Start with the [odd-window pairing transfer](https://github.com/eliottcassidy2000/math/commit/d42418b93a732a0aed77ce43fc8c9bd7b29b5e31) and the [entropy lower bound tending to two](https://github.com/eliottcassidy2000/math/commit/ab970ff847ddc4eb84c111a8805688836163a2ab). The elementary forbidden-run upper bound only separates the branching rate from two exponentially weakly. An orthogonal-projection model gives a polynomial separation.

For odd window width m≥3, let A_m be the unweighted state transfer on partitions of the window into pairs and one singleton, and λ_m its spectral radius. Then

    λ_m ≤ 2 (1−1/m)^(1/(2m)) ≤ 2−1/m².

In particular the known construction and this bound give an entropy deficit bracket of order at least m^−2 and at most m^−1 in 2−λ_m. No claim of the correct order is made.

## The two moves are a rotation after one projection

Represent the pairing as a perfect matching of the m physical positions and a distinguished dummy *, joined to the singleton. Let R be left rotation of the physical positions. Let T_i relabel the matching by the transposition exchanging i and *. Let P_i project onto basis matchings containing the pair i−*. These are orthogonal subspaces, and Σ_i P_i=I. Each T_i is an involutive orthogonal operator, fixes the P_i subspace pointwise and preserves its complement. Therefore

    Q_i = (I+T_i)/2 − P_i

is an orthogonal projection and P_i Q_i=0.

For an allowed departure at position 0, the first transfer move rotates the matching (the departing pair's label is appended); the second first switches the two pairs incident to 0 and * and then rotates (the old singleton is appended). If the departing position was the singleton, both moves are disallowed. Consequently, with column-vector convention, A_m/2=R Q_0. After m steps, the normalized transfer is a product of the m distinct Q_i in their cyclic order: R^m=I and conjugation by R permutes the Q_i.

## The one-sweep energy loss

Relabel the projections in the product order, write v_0=v, v_i=Q_i v_(i−1), and d_i=v_(i−1)−v_i. Orthogonal projection gives

    L := Σ_i ||d_i||² = ||v||²−||v_m||².

Since P_i v_i=0, one has P_i v = Σ_(j≤i) P_i d_j. Cauchy–Schwarz, followed by the mutual orthogonality of the P_i, yields

    ||v||² = Σ_i ||P_i v||²
           ≤ Σ_i i Σ_(j≤i) ||P_i d_j||²
           ≤ m Σ_j Σ_i ||P_i d_j||²
           = m L.

Thus the full sweep has squared operator norm at most 1−1/m, proving the claimed radius bound. The final inequality follows from concavity of x↦x^(1/(2m)). The argument also bounds the count after t extra slots by m!!·2^t·(1−1/m)^(floor(t/m)/2), since both the initial and final all-ones vectors have norm sqrt(m!!). The bound uses the fact that the forbidden singleton positions partition the state space; bounding the m losses independently would throw away one power of m.

This is an exact relation between the path-pairing transfer and a product of conditional averaging projections on a matching state space. It is not an identification with the ordinary unmarked tournament metagraph.

## Transfer replay

The code verifies both legal moves under the dummy relabeling for every pairing through width 11.

```js
function check(m){
 const rows=[];
 function match(free,P){
  if(!free.length){rows.push(P);return;}
  const [a,...rest]=free;
  for(const b of rest){const Q=P.slice();Q[a]=b;Q[b]=a;match(rest.filter(x=>x!==b),Q);}
 }
 match(Array.from({length:m+1},(_,i)=>i),[]);
 const rename=(P,g)=>{const Q=[];P.forEach((j,i)=>Q[g(i)]=g(j));return Q;};
 const R=i=>i===m?m:(i+m-1)%m, T=i=>i===0?m:i===m?0:i;
 const label=P=>P.slice(0,m).map((j,i)=>Math.min(j,i));
 const norm=A=>A.map(x=>A.indexOf(x)).join(",");
 for(const P of rows){
  const A=label(P), tail=A.slice(1);
  if(P[0]===m){if(tail.includes(A[0]))throw Error("singleton");continue;}
  const trans=[norm([...tail,A[0]]),norm([...tail,A[P[m]]])].sort();
  const matrix=[norm(label(rename(P,R))),norm(label(rename(rename(P,T),R)))].sort();
  if(trans.join("|")!==matrix.join("|"))throw Error("transfer mismatch");
 }
 return rows.length;
}
console.log([3,5,7,9,11].map(check));
```
