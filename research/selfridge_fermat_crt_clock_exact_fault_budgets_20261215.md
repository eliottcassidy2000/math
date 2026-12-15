# Exact fault budgets for the 36-by-64 CRT comparison

This follows [Hardy’s additive/product split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dce023c17a0332799e32ff8af4d1f6c7887820de/notes/hardy_s_unit_height_pascal_35_selfridge_fermat_20261215.md) and the [35-lane Fermat-clock comparison](gilbreath_35_lanes_fermat_cubic_face_and_odd_cycle_20261215.md). The [shared-input warning from the Haar gallery](heraclitus_simultaneous_haar_height_runs_different_lines_20261215.md) suggests asking which *joint* phase coordinates must actually be retained. Here the model is finite and all 576 phase labels are arbitrary bits. These are not prime divisibility bits with arithmetic promises, nor transport maps in a shtuka.

## Marginals and direct phase probes

Trust all named period-36 and period-64 marginals: the XOR of the phase labels in each residue class at that modulus. A direct product probe measures the bit on one compatible pair of residues, hence at one of 576 phases. The CRT graph has a vertex per residue on each side and an edge per compatible pair. Compatibility is agreement mod 4, so the graph is four disjoint copies of K_(9,16).

For a fixed bank B of distinct direct probes, its minimum ambiguity distance is exactly
`min over simple cycles C of |C ∩ B|`.
The difference of any two candidate labelings with equal marginals is an even subgraph, decomposable into edge-disjoint cycles. Each cycle alone is a candidate difference, with identical marginal readings. Thus W total unknown wrong bits and E known erasures on the direct probes can be corrected exactly when the distance is greater than 2W+E. This model charges no errors to the trusted marginals, no repeated probe, and makes no adaptive-query claim.

## Exact maxima for omitted reads in K_(m,n), m,n≥2

- **No faults (distance ≥1): m+n−1 omissions.** The omitted edges must form a forest. Take any spanning tree.
- **One erasure (distance ≥2): m+n−2 omissions.** Each omitted component must be an induced tree. A non-omitted chord in a component would close a one-probe cycle; conversely a cycle with only one probe is such a chord. In a complete bipartite graph each component is a star or singleton, so at least two components are needed. Use two oppositely centered stars: omit all edges from a distinguished left vertex to right vertices other than the right center, and all edges from the distinguished right vertex to left vertices other than the left center.
- **One wrong bit, or two erasures (distance ≥3): one omission.** Any two omitted edges lie on a 4-cycle, whether adjacent or disjoint, because both parts have at least two vertices. With two omissions that cycle has at most two probes. One omission works since the shortest cycle has length four.
- **One wrong bit plus one erasure, or three erasures (distance ≥4): no omissions.** Every edge lies on a 4-cycle; using every probe gives distance four. Greater distance is impossible with distinct single-use probes.

For the combined clock this gives exactly **480, 484, 572 and 576** direct readings respectively. The large jump from one erasure to one wrong bit comes from 4-cycles, not from a change in dimension of the marginals. For a masked comparison graph the same cycle formula still holds, but the exact counts can change. This supplies a sharp benchmark for whether an operation preserves named overlap bits, beyond knowing that its products span the phase space.

## Replay on small complete bipartite graphs

```js
const pop=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
for(let m=2;m<=4;m++)for(let n=2;n<=4;n++){
 const L=m*n, X=(1<<L)-1, g=(i,j)=>1<<(i*n+j), gens=[];
 for(let i=1;i<m;i++)for(let j=1;j<n;j++)gens.push(g(0,0)^g(i,0)^g(0,j)^g(i,j));
 const code=[0];for(const x of gens)code.push(...code.map(y=>y^x));code.shift();
 const max=[0,0,0,0];
 for(let U=0;U<=X;U++){
  let d=4;for(const x of code){d=Math.min(d,pop(x&~U));if(!d)break;}
  for(let i=0;i<d;i++)max[i]=Math.max(max[i],pop(U));
 }
 if(max.join()!==[m+n-1,m+n-2,1,0].join())throw Error([m,n,max]);
}
const counts=[25-1,25-2,1,0].map(omit=>4*(9*16-omit));
if(counts.join()!=="480,484,572,576")throw Error(counts);
```
