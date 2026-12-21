# A Recamán memory board, and four distinct automorphism-tower halting questions

The [Recamán landing-gate work](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) identifies the retained visited set, not a Hamilton-path count, as the operative memory. Its [shared two-switch board](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_joint_ternary_followup_20261201/README.md) makes the analogous distinction between separate scalar readings and a joint state. Here is a static tokenizer for the entire visited-set memory that is *invisible to both* the Hamiltonian count and the full automorphism group, followed by precise alternative targets for the conjectured halting encoding.

## Fixed-size tournament blocks that hide a complete visited bitmap

Use lexicographic unordered pairs (i,j), 0≤i<j<6, as the mask positions, with bit 1 oriented i→j. Masks **20 and 26** give strongly connected rigid tournaments, each with exactly **19** Hamiltonian paths, and sorted outdegrees respectively **(1,2,2,2,4,4)** and **(1,1,3,3,3,4)**. A direct 720-permutation check verifies the counts and rigidity.

For a visited set S in {0,…,B}, take the ordered join of B+1 such blocks, selecting mask 26 at precisely the positions in S. The strong components are the blocks in their fixed total order. Therefore the tournament's isomorphism type recovers *every bit*, not merely the cardinality. Yet all 2^(B+1) states have the same vertex number, the same Hamiltonian count 19^(B+1), and the same trivial automorphism group. The exponential state distinction is genuine, and the automorphism functor discards all of it in one step.

For the Recamán rule, a present-state register contains the current index n, value x, and S. At (n,x)=(10,20), the synthetic histories S={0,9,20} and S'={0,8,20} differ only at the relevant membership test and an irrelevant balancing slot. The next branch is 31 versus 9. These are test states, not two actual prefixes of the same deterministic sequence. The graph can preserve that exact distinction while its abstract automorphism group cannot.

More drastically, a finite machine transition log can be written by appending a fixed number of these six-vertex blocks per transition, with a start code for the initial configuration. Recover the log from the ordered components and replay it. Freeze the append rule exactly on a halting state. Eventual tournament-isomorphism stabilization of this **externally specified** append process is then halting-complete. All its automorphism groups are trivial, so this easy universality is not an ordinary automorphism-tower construction. There is no computational step hiding in the tournament functor.

## Four different targets, with barriers

Write G_(i+1)=Aut(G_i) on finite multiplication tables. Isomorphism, centerlessness and completeness are decidable on each finite rung.

1. **First centerless rung.** Reaching a centerless group is equivalent to reaching a *complete* group at some finite later stage: [Wielandt's theorem, as presented by Thomas](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=9), finishes the finite tail, and centerlessness persists thereafter. Thus the canonical inner-map halting conjecture can be restated exactly as undecidability hardness for **centerless entry**. A compiler with always-centerless starts cannot work, even if their finite heights are very large.
2. **First adjacent abstract isomorphism.** This is weaker than reaching a complete group. For example D₈ (order eight) has Aut(D₈)≅D₈ and nontrivial center. Writing D₈=⟨r,s⟩ with r of order four, every automorphism sends r to r^±1 and s to one of the four reflections, giving the affine dihedral group on four residues. The inner map has a kernel throughout. Thus both endpoints should be reported, not conflated. The abstract fixed-point set and the complete-entry set are separately computably enumerable.
3. **Any repeated isomorphism type.** This is equivalent to bounded group order along the whole orbit: finitely many tables of bounded order imply a repeated type, and determinism gives a periodic tail. The complement, nonrepetition, is equivalent to the orders tending to infinity (each bounded set of types has only finitely many visits along a nonrepeating orbit). To strengthen a halting compiler, require complete entry for halters and order escape for nonhalters. A computable upper bound on the orders along *all nonhalting* outputs would instead decide the machine problem: compute until a stable complete rung, a repeated noncomplete type, or an order above that bound.
4. **A seed only in the limit.** For complete-entry, a one-mind-change version is trivial, not a substitute for the conjecture. Output D₈ until a halt is observed, then output the trivial group forever. The limiting seed has precisely the right property; there is no computable deadline for when the seed is final. Thus a family of correct bounded computations or approximations has not built one computably issued finite seed.

A further **tournament-only** constraint is exact. A full automorphism group of a finite tournament has odd order, since any involution would reverse an arc between a swapped pair. [Moon's realization theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CF0B648313DD8BE07D726932193D9044/S0008414X00035598a.pdf/tournaments-with-a-given-automorphism-group.pdf#page=1) supplies the converse. A round-by-round representation by full tournament automorphism groups can therefore only carry odd-order rungs. Marking or using arc symmetries changes the admissible representation; unpacking and rebuilding tournaments using an external rule changes the dynamics.

**Next proof target.** Pick one readout explicitly. For the canonical problem I would prioritize a uniform family of centerful states with an intrinsic, computable simulation decoder, and aim to prove the center is lost exactly at machine halt. Test a proposed memory register by constructing two legal marked states with the same unmarked group and different forced next transitions. A collision rules out that decoder before attempting a global simulation theorem. Even a rank-by-rank gadget is not enough unless the same fixed automorphism operation realizes the transition without an external clock or re-encoding.

## Six-vertex replay

```javascript
const n=6, E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const P=[];
function perms(a=[],used=0){
  if(a.length===n){P.push(a);return;}
  for(let j=0;j<n;j++)if(!(used>>j&1))perms(a.concat(j),used|1<<j);
}
perms();
function check(mask){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],k)=>{A[i][j]=mask>>k&1;A[j][i]=1-A[i][j];});
  for(let s=0;s<n;s++){
    let seen=1<<s;
    for(let t=0;t<n;t++)for(let i=0;i<n;i++)if(seen>>i&1)
      for(let j=0;j<n;j++)if(A[i][j])seen|=1<<j;
    if(seen!==63)throw Error("not strongly connected");
  }
  const H=P.filter(p=>p.slice(1).every((j,k)=>A[p[k]][j])).length;
  const aut=P.filter(p=>E.every(([i,j])=>A[i][j]===A[p[i]][p[j]])).length;
  const degrees=A.map(row=>row.reduce((x,y)=>x+y)).sort().join("");
  return [H,aut,degrees];
}
if(JSON.stringify([check(20),check(26)])!==JSON.stringify([[19,1,"122244"],[19,1,"113334"]]))
  throw Error("block receipt differs");
```

## A finite seed cannot supply all future center failures from its own descendants

Fix a rung G_i and let f_(i,j):G_i→G_j be the composite of the canonical maps to inner automorphisms. The kernels form an increasing chain of subgroups of the finite G_i. There are at most floor(log₂|G_i|) strict increases, and after the last one every later conjugation map is injective on f_(i,j)(G_i). Equivalently, the center of G_j has trivial intersection with that descendant subgroup after that point. The time of the last increase has not been bounded by this argument.

Thus, in a tower that never reaches a centerless rung, all sufficiently late nontrivial central elements lie outside the descendant image of **any one fixed finite rung**. This is an exact guide for a memory circuit: protecting or tracking finitely many original marks can never by itself certify persistent failure of centerless entry. Like the [finite-band Recamán gate](../05-knowledge/results/recaman_852655_landing_gates_20261201/README.md), the assertion is eventual for each fixed register, not a uniform bound on a moving register.

The D₈ fixed type demonstrates the distinction explicitly. Identify its automorphism group with D₈ by a=(r↦r,s↦rs) and b=(r↦r⁻¹,s↦s), sending the original rotation/reflection labels to a,b. The canonical map reads r↦r² and s↦s in these successive labels. The image of the initial rung goes D₈→⟨r²,s⟩→⟨s⟩, then the marked image is carried injectively. Every full rung still has the nontrivial center ⟨r²⟩. Merely checking the protected image, even forever after its last loss, would miss that center.
