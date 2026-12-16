# Exact scalar cycle recovery from the Moore-57 joint exterior incidence

Conditional on the 90-site equality word. [Cauchy's joint exterior Gram](https://github.com/eliottcassidy2000/math/blob/dd7da4a0d0af304ea219c0d01628c84a61302e0a/research/moore57-support90-joint-outside-gram-smith.md) retains the 45×45 two-packet anchors in the same outside register as the five-packets. [Neményi's outside walk spectrum](https://github.com/eliottcassidy2000/math/blob/28ba9cc75e5317fbb3e2192b716d7218b84d3e4c/research/moore57-support90-two-sign-outside-walk-spectrum.md) recovers the pooled cycle lengths. Here one determinant residue gives the full pooled lengths, and a second marked determinant residue distinguishes the signs. This does not infer cycle adjacency from an unmarked determinant, reconstruct the cross-packet transport, or settle equality.

Let C be the disjoint support cycles. The full support-to-outside incidence Gram is (56I+J_{90}-C-C^2), by the Moore equation. A one-sign restriction uses (J_{45}) and that sign's cycles. In a cycle of length l put (R_0(t)=2, R_1(t)=t, R_{l+1}(t)=tR_l(t)-R_{l-1}(t)) and
```
D_l = (R_l(7)-2)(R_l(8)-2(-1)^l).
```
Indeed (56I-C-C^2=(7I-C)(8I+C)), and the cycle characteristic determinant is (R_l(t)-2) by its cyclic roots of unity. The only affected eigenmode from the all-ones correction is the global constant: it changes 50 to 95 for one sign and 50 to 140 for both. Therefore the determinants are (19/10prod D_l) and (14/5prod D_l), respectively.

There are 643 partitions of 45 into lengths at least five and 102,928 pooled partitions admitting a 45|45 split. The exact replay below proves:
- The **one-sign determinant modulo 2^65** identifies its entire length multiset. Modulo 2^64 the only collision replaces two 6-cycles by one 12-cycle in (6^6,9).
- The **joint determinant modulo 2^134** identifies the pooled length multiset. Modulo 2^133 the only collision makes the same replacement in (6^{12},9,9).
- Reading the joint residue and one named-sign residue suffices for both signs; remove the decoded sign from the pooled multiset. These precision cutoffs are sharp on the algebraically allowed partition banks, not asserted sharp for unknown realizable Moore graphs.

The matching exceptional swap is not merely a duplicated hash. The recurrence gives (D_6^2-D_{12}=-4D_6(R_6(7)+R_6(8))). Here (v_2(D_6)=10, v_2(D_9)=7, v_2(R_6(7)+R_6(8))=6), so the two exact difference valuations are 64 and 133. This is a direct analogue of keeping the conductor digit after the two octavic charts share an apparent lower read.

## Odd local modes on the joint frame
For a prime p≥7 the two quadratic factors (S^2-7S+1) and (S^2+8S+1) have pairwise distinct roots in an unramified extension of Q_p. Their mod-p periods in the table below are verified by the finite quadratic-ring recurrence used in the replay. The first power at that period differs from one to valuation exactly one; thus for any cycle length divisible by the period h, its two slots have exponent (1+v_p(l/h)), by odd-prime lifting the exponent. Other lengths contribute no slot. The sole global constant correction is one extra order-7 slot, since 140/50 has 7-adic valuation one and no other valuation for p≥7.
```
prime         7       11      13
trace 7       4        5       7
trace −8      3        5      14
```
For p=3 the all-ones correction is harmless on the invertible S=1 sector: its rank-one perturbation squares to zero (90=0 mod3). Mod 5 total sum is forced zero exactly as in the individual packet proof, using (90/5=18
otequiv1) when all lengths are multiples of 5. The nullity is (4c_5+(c-c_5)-1) if any length is prime to 5, and (4c_5) otherwise. The single total constraint is now shared by the two signs; if each has a length prime to 5 the joint nullity is one larger than adding the separate packet nullities.

```js
function seq(t){let R=[2n,BigInt(t)];while(R.length<=45)R.push(BigInt(t)*R.at(-1)-R.at(-2));return R;}
const a=seq(7),b=seq(8),D=l=>(a[l]-2n)*(b[l]-(l%2?-2n:2n));
const bank=[];
function rec(s,lo,L,P){if(s===0){bank.push([L,P]);return;}for(let l=lo;l<=s;l++)if(l===s||s-l>=l)rec(s-l,l,[...L,l],P*D(l));}
rec(45,5,[],1n);
function run(sets,bits,expected,exception){
 for(const k of [bits-1,bits]){
  const m=1n<<BigInt(k), H=new Map, collisions=[];
  for(const [key,d] of sets){const z=d%m;if(H.has(z))collisions.push([H.get(z),key]);else H.set(z,key);}
  if(H.size!==expected-(k===bits-1?1:0))throw Error([k,H.size]);
  if(k===bits-1&&JSON.stringify(collisions.map(x=>x.sort()).sort())!==JSON.stringify([exception.sort()]))throw Error(collisions);
 }
}
if(bank.length!==643)throw Error('partitions');
run(bank.map(([L,P])=>[L.join(','),19n*P/10n]),65,643,['6,6,6,6,6,6,9','6,6,6,6,9,12']);
const B=new Map;
for(let i=0;i<bank.length;i++)for(let j=i;j<bank.length;j++){
 const [L,P]=bank[i], [M,Q]=bank[j], k=[...L,...M].sort((a,b)=>a-b).join(',');
 if(!B.has(k))B.set(k,14n*P*Q/5n);
}
run(B,134,102928,[[...Array(12).fill(6),9,9].join(','),[...Array(10).fill(6),9,9,12].join(',')]);
function vp(x,p){if(!x)return Infinity;let j=0;while(x%p===0n){j++;x/=p;}return j;}
for(const [p,t,k] of [[7,7,4],[7,-8,3],[11,7,5],[11,-8,5],[13,7,7],[13,-8,14]]){
 const P=BigInt(p),T=BigInt(t);let a=1n,b=0n;
 for(let j=1;j<=k;j++){[a,b]=[-b,a+T*b];const w=Math.min(vp(a-1n,P),vp(b,P));if(j<k?w!==0:w!==1)throw Error([p,t,j,w]);}
}
console.log('643 signed and 102,928 pooled partitions; sharp bits 65 and 134; six tame-root tests.');
```

## Named saturation bound on the cross-packet grid surplus

[Erdős's grid compression](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md) defines surplus E_ij in 0..10. Fix plus support row i and a set S of s minus columns with saturated surplus 10. Each of the ten positive five-packets P at i partitions S among the opposite packet blocks adjacent to P. These blocks have disjoint supports within that neighbor list, and each negative packet is adjacent to at most one of the ten P (two would create a 4-cycle through i). Every pair of distinct minus support sites lies together in at most one negative packet overall; if they are at distance one or two in their support cycles, none contains the pair. Let b(S) count those forbidden pairs, and let d_P be the opposite packet degree of P. This gives the coupled necessary inequality
```
Σ_(P at i) min { Σ_b binom(s_b,2) : Σ_b s_b=s, 0≤s_b≤5, 1≤b≤d_P }
  ≤ binom(s,2)−b(S).
```
The inner minimum comes from counts differing by at most one. The same test works with rows and columns exchanged. In particular, if at least seven packets at i have opposite degree 3, four saturated columns would force at least seven distinct pairs out of six, impossible. And if all ten have degree ≤4, then five saturated columns force every degree exactly 4, every local allocation to be (2,1,1,1), and all ten unordered pairs of their anchors to be covered once; no two of these anchors may be at distance one or two. Equivalently every saturated five-set at a degree-four row is a fully named transversal certificate, not just an allowed value of each of its five entries separately. This answers the joint rather than entrywise saturation question; it does not show saturation happens.

## Independent short certificate for the nonnegative real reconstruction

Take the original 0/1 cross graph K and any other nonnegative real matrix with the same two named coverage banks. The difference in a changed row or column has both signs (the column sums of the incidence matrix are five); each supported positive five-set has all its five marked sites covered by negative five-sets. A distinct five-set meets it at most once, so at least five distinct negative entries are required. These negative entries are actual edges of K. Thus [Hardy's two-step-pair argument](https://github.com/eliottcassidy2000/math/blob/8523bdbf97f1bd6517e1c60c36e009e4d196213c/research/moore57-support90-cross-packet-hidden-trade-44.md) applies without integrality of the candidate and gives at least k=44 changed packets on both shores (k is the smaller count).

[The exact joint moment](https://github.com/eliottcassidy2000/abstract-structures/blob/4f1b2ce5863c5827aa39c02b89029d2ad3f2d1e0/abstract-concepts/moore57-named-grid-packet-switch-36-per-shore.md) yields 8100 ≥ 4710+9B+4k for B cross edges, because each changed packet has cross degree at least five. The degree sum on one shore also gives B≥270+2k. Combining gives 22k≤960, or k≤43. This gives real uniqueness using just the two-step same-sign pair exclusions and one scalar joint budget: no enumeration, no degree bound on the alternative matrix, and no need to observe named zero-packet contacts. It complements [Shannon's zero-packet-charge LP proof](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) and [Hadamard's concurrent integer moment closure](https://github.com/eliottcassidy2000/math/blob/e6ad2073f0ea7943140237c040d7f451570d259a/research/moore57-support90-cross-packet-rigidity-joint-moment.md).
