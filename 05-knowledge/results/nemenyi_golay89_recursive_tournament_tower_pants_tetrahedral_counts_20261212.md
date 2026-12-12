# The 89-adic Fibonacci tournament tower: two choices per level and exact marked gluing counts

The [89-cell torsion dictionary](https://github.com/eliottcassidy2000/math/commit/877b7247b1141dd3dc56d8c16caa8bfe68c20266) identifies the two affine tournament types on F_89 with translation and the 11-cycle multiplier symmetry. The same clock at all powers of 89 gives a genuine recursive tower. It also has a simple exact measure of how much information a two-, three-, or four-mark gluing retains.

## Prime-power classification

Let p=89, H=<2> in F_p^×, and H_k=<2> in (Z/p^k)^×. Since 2^11−1=23·89, the latter has order 11p^(k−1), so it is the full inverse image of H under reduction. The projective Fibonacci ratio generates this same subgroup. Consider tournaments on Z/p^k invariant under every translation and H_k multiplication.

The nonzero differences of valuation t (0≤t<k) have eight H_k-orbits: they are indexed by the H-coset of d/p^t mod p. In each layer, choose one coset from each opposite pair as the forward differences; there are 16 choices. This gives exactly **16^k labeled connection sets** on the fixed coordinate carrier. In least-significant-first digit order the tournament is a lexicographic product of k base tournaments: the orientation of a pair is set at its first differing digit. No farther digit matters to that edge.

There are **exactly 2^k unlabelled isomorphism classes**, one for every word in the two base types. To see the converse to the evident word construction, recover the factors from graph structure. Each base is strongly connected (a nonzero forward step traverses the prime carrier cyclically) and vertex transitive. In a strongly connected tournament maximal proper modules are disjoint: overlapping incomparable modules have a module as their union, and if the union is the whole vertex set, their two differences and their intersection are ordered in a transitive three-part chain, impossible in a strongly connected tournament. Thus in a vertex-transitive prime-order base the maximal proper modules are singletons; their equal sizes divide p. In a lexicographic product, an outer digit fiber is a module. If a module projects to two or more outer digits, its projection is a module in the base (use any vertex of an outer digit absent from the projection). Hence it projects onto the whole base. If it omits a vertex above any digit, that vertex's uniform relation to the entire module would force the digit to be a source or a sink in the base. Thus no proper module meets more than one outer fiber. The maximal proper modules are exactly the fibers; recursively recover the ordered word of base types.

In particular reducing the p-adic carrier by its last digit gives the shorter word. This is a quotient by twin blocks, not a claim about arbitrary tournament deck deletion.

## Full symmetry and relative phases

Let G be the common base automorphism group F_p⋊C_11, of order 979. Canonicity of the outer modules says the whole symmetry group is the iterated wreath action: permute the p outer fibers by G, and then act independently within each fiber by the shorter-word group. Its order is

    979^(1+p+⋯+p^(k−1)).

The original affine symmetry at level k is just a subgroup, of order 11p^(2k−1). The independent permutation freedoms within the fibers are essential. No assertion is made that a nonabelian simple ambient projective group acts on the oriented tournament.

For s ordered vertex marks (allowing repeats), let R_s(k) be the number of diagonal automorphism orbits on their joint positions. Equivalently, fixing the first anchor leaves the orbits of the other s−1 marks under its stabilizer. These marks are an exact phase count when s distinguishable ports independently select a target in the same tournament block. By [the relative-pants criterion](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/tournament_size_transfer_fermat_pants_roth_erdos_20261211.md), the pair count is precisely the two-port relative target phase, not the rank of the whole metagraph. The first values are

    R_2(k) = 1 + 8k;
    R_3(k) = 1 + 624k + 96k²;
    R_4(k) = 1 + 37976k + 24576k² + 1536k³.

**Why:** partition the marked indices according to which outer digit they use. If there are q distinct digits, the base contributes a_q orbits, with a_1=1 and a_q=p(p−1)⋯(p−q+1)/979 for q≥2 because an affine map fixing two distinct points is identity. On each block B of equal digit, the inner marks contribute R_|B|(k−1) independently. Multiply within each set partition and sum over partitions. For two marks this adds eight noncoincident phases per level. For three marks the increment is 24 R_2(k−1)+696; for four it is 32 R_3(k−1)+24 R_2(k−1)²+4176 R_2(k−1)+59856. These yield the formulas from R_s(0)=1. Thus the three- and four-mark geometry grows polynomially even while the number of vertices grows exponentially. At k=1 the respective counts are 9, 721, and 64,089.

This is a marked ternary/tetrahedral comparison, not a degree-four graph claim. It also gives no full-rank independent set for the ordinal Ramsey problem: these are finite transitive quotients or lexicographic carriers, whereas the cofinal extension problem in #592 depends on retaining compatibility across all ordinal levels.

## Replay

Checks 79,988 two-level labeled orientations, rectangular digit order, and the orbit polynomial identities through eight levels, with a base Burnside check.

```js
const P=89, mod=(x,m)=>(x%m+m)%m;
function val(d){let j=0;while(d&&d%P===0){d/=P;j++;}return [j,d];}
let checks=0;
for(const [m0,m1] of [[0,0],[0,2],[2,0],[2,2]]){
 const S=[m0,m1].map(mark=>new Set(Array.from({length:44},(_,i)=>{let e=i%4+((mark>>(i%4)&1)?4:0)+8*Math.floor(i/4),t=1;while(e--)t=t*3%P;return t;})));
 for(let i=0;i<20000;i++){
  const x=(i*97+17)%7921,y=(i*587+19)%7921;if(x===y)continue;
  const [j,d]=val(mod(y-x,7921));
  const left=x%P,right=y%P;
  const direct=left!==right?S[0].has(mod(right-left,P)):S[1].has(mod(Math.floor(y/P)-Math.floor(x/P),P));
  if(direct!==S[j].has(d%P))throw Error("digit orientation");checks++;
 }
}
let R=[1n,1n,1n,1n],B=89n*11n;
for(let k=1n;k<=8n;k++){
 const [,a,b,c]=R;
 R=[1n,a+8n,b+24n*a+696n,c+32n*b+24n*a*a+4176n*a+59856n];
 if(R[1]!==1n+8n*k||R[2]!==1n+624n*k+96n*k*k||R[3]!==1n+37976n*k+24576n*k*k+1536n*k*k*k)throw Error("marks");
 if(k===1n&&[2n,3n,4n].some((j,i)=>(89n**j+890n)/B!==R[i+1]))throw Error("Burnside");
}
console.log(checks);
```
