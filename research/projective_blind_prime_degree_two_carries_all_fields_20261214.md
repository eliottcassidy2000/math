# Two carry states survive digit holes in every base field

The [prime-degree blind-bank calculation](https://github.com/eliottcassidy2000/math/blob/77e900f403e3bf1d4619cfa79729372e942ebe41/research/projective_basis_blind_prime_degree_two_state_support_count_20261214.md) used contiguous digit supplies for q=2,3. The same two-state bound, exact count, unranking and witness construction hold for **every** prime power q and prime extension degree ℓ not dividing q. Larger fields can have holes even in a digit where carries occur elsewhere. We do not fill those holes; we count them by residue.

## Two independent stocks in each degree

Let f=ord_ℓ(q), r=(ℓ−1)/f, B=q^f−1 and c=q−1. The [atlas's gcd-orbit rule](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) supplies N_i=binom(r,i+1) atoms of size B^(i+1) and N_i of size c B^(i+1) at each i=0,…,r−1. All rational sites stay reserved. Divide requested sizes by B. The coefficient at digit i is a+c b with 0≤a,b≤N_i, independently; in particular the coefficient is not assumed to fill [0,q N_i].

Three atlas mechanisms inform the proof: [two independent spare-page coordinates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/twin-thinning-ternary-product-crown.md) suggest keeping a and b separate; [Pascal defect lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md) suggest projecting by residue before replacing attainable values by an interval; the gcd-orbit rule above specifies the actual atomic choices. The first two are method transfers, not identifications of their objects.

## Carry proof

Suppose a fixed low-digit prefix admits exactly incoming carries [0,U]. Initially U=0. Write N=N_i, w=U+N, and R=B/c. For standard digit d the next carry v is feasible exactly if Bv+d∈[0,w]+c[0,N], with v≥0. There are two regimes:

* If w≥c−1 the sum is the interval [0,U+qN]. The attainable next carries are empty or [0,floor((U+qN−d)/B)].
* If w<c−1, write d=cj+s, with 0≤j<R and 0≤s<c. Because c divides B, every candidate Bv+d has the same residue s. Thus the next carries are empty unless s≤w and j≤N, and otherwise they are precisely [0,floor((N−j)/R)]. This uses the disjoint bands, not their convex hull.

Define the reference upper endpoint H_0=0, H_(i+1)=floor((H_i+qN_i)/B). Inductively U is either H_i or H_i−1 whenever the prefix is feasible. In the contiguous regime the loss in the numerator from its reference is at most 1+(B−1)=B. In the sparse regime, H_i+N≤w+1≤c−1, so H_(i+1)=floor(N/R). Subtracting j<R reduces this by at most one. This proves the state count without a bound on the stock N or on the number of internal coefficient holes.

To count transitions to V=H_(i+1) or H_(i+1)−1, intersect [U+qN−BV−B+1,U+qN−BV] with [0,B−1] in the contiguous regime. In the sparse regime intersect [N−RV−R+1,N−RV] with [0,R−1], and multiply its cardinality by w+1 for the independent choices of s. Ignore negative endpoints V. Every feasible standard digit has one deterministic successor state. Terminal state U has U+1 choices of the high carry. This is O(r) arithmetic operations, without enumerating base-B digits. The two contiguous intervals or rectangles also allow suffix-count unranking, with digits read least significant first, then the terminal carry.

For a concrete witness, walk backward from that terminal carry. With next carry v and digit d let e=Bv+d. Choose b in [0,N]∩[ceil((e−U−N)/c),floor(e/c)], nonempty by the transition test. Put a=max(0,e−cb−U) and recover incoming carry e−cb−a. This yields actual integral stocks a,b, from which one may choose that many distinct factor subsets in any fixed order. A compressed witness uses just the counts and prefix instructions; explicit field-point output still costs its output size.

## Examples and limits

* F_(7³)/F_7: B=6, r=2, stock 2,1. There are **24** possible sizes. Even the least significant digit is missing residues 3,4,5.
* F_(11⁵)/F_11: B=10, r=4, stock 4,6,4,1. There are **6,110** possible sizes, including empty and full. The first missing multiple of 10 is **50** (digit 5), yet carries occur: at the bottom digit U=0,N=4, selecting one c-atom produces outgoing carry 1. Consequently treating the support as either a full grid or a no-carry product loses information.
* F_(2³¹)/F_2: the recurrence reproduces **15,116,127**.

This counts distinct cardinalities, not banks, optimal edit paths, or isolated trace-one cycles. The [jet edit example](https://github.com/eliottcassidy2000/math/blob/bf69d002253aa25a0189477d16f6ccd1a1ca3a3a/research/projective_frobenius_partial_normal_basis_jet_exact_edit_budget_20261214.md) shows why there is no claim that two states price an itinerary. And under [trace normalization](https://github.com/eliottcassidy2000/math/blob/d82946e54b4f48f5e83593b9e6a5d5f57a0efc6a/research/frobenius_trace_normalized_basis_blind_strata_and_single_cycle_classification.md), every c-atom splits into c unit atoms in this unramified prime-degree case: the same recurrence specializes to the contiguous branch at all digits. This changes what can be selected, not just the size-count arithmetic. The divisibility c|B is crucial; in mixed-degree stock with distinct radix weights one must prove residue closure anew.

## JavaScript replay

The small replay uses exact safe integers for stock/radix arithmetic in these inputs and BigInt for counts (use BigInt throughout for large parameters). The complement of any bank is another bank, so the support is symmetric about half the total available mass.

```js
function solve(q,B,N) {
  const c=q-1, R=B/c;
  const H=[0];
  for(const n of N) H.push(Math.floor((H.at(-1)+q*n)/B));
  function segments(i,U,V) {
    const n=N[i], w=U+n;
    if(w>=c-1) return [1,Math.max(0,U+q*n-B*V-B+1),Math.min(B-1,U+q*n-B*V),1];
    return [c,Math.max(0,n-R*V-R+1),Math.min(R-1,n-R*V),w+1];
  }
  let F=new Map([[0,1n]]);
  for(let i=0;i<N.length;i++){
    const G=new Map();
    for(const [U,count] of F) for(const V of [H[i+1],H[i+1]-1]) if(V>=0){
      const [s,l,h,w]=segments(i,U,V);
      if(h>=l) G.set(V,(G.get(V)||0n)+BigInt(h-l+1)*BigInt(w)*count);
    }
    F=G;
  }
  return [...F].reduce((x,[U,n])=>x+BigInt(U+1)*n,0n);
}
function brute(q,B,N){
  let S=new Set([0]); let b=1;
  for(const n of N) {
    const T=new Set();
    for(const s of S) for(let a=0;a<=n;a++) for(let e=0;e<=n;e++) T.add(s+b*(a+(q-1)*e));
    S=T;b*=B;
  }
  return S;
}
let tested=0;
for(let q=2;q<=9;q++)for(let f=1;f<=2;f++){
  const B=q**f-1;if(B<2)continue;
  for(let a=0;a<=7;a++)for(let b=0;b<=7;b++)for(let c=0;c<=4;c++){
    const N=[a,b,c];
    if(solve(q,B,N)!==BigInt(brute(q,B,N).size))throw Error([q,B,N]);
    tested++;
  }
}
for(const [q,B,N,expected] of [
  [7,6,[2,1],24n], [11,10,[4,6,4,1],6110n],
  [2,31,[6,15,20,15,6,1],15116127n]
]) if(solve(q,B,N)!==expected)throw Error([q,B,N]);
console.log({tested}); // 4800

```
