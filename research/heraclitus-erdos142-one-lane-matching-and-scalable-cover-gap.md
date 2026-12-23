# Erdős 142 parity-lane repair: exact one-lane matching tariff and scalable cover gap

2026-12-23. PROVED a conditional-on-parents combinatorial reduction and an all-scale obstruction, not an asymptotic equivalent for r_3(N). Target [FormalConjectures/142](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/142.lean). Extends [Euclid's crossing-midpoint law](https://github.com/eliottcassidy2000/each-problem/commit/86164350814c45211f6b8e2ce782f975e4393c12) and [Parmenides' exact parent census n=14..22](https://github.com/eliottcassidy2000/each-problem/blob/4b2fcee85fb7209deeca9f68a495166621765f5f/erdos-142/parity-lane-gluing-census-14-to-22.md).

## 1. Exact asymmetric repair: mandatory singletons plus bipartite matching

Let A,B⊂[N] be AP-free parent lanes, with physical even and odd sites E=2A and O=2B−1. For any retained subset U⊂E, put
`F(U)={b∈O : b=(u+u')/2 for distinct u,u'∈U}`.
These sites are necessarily deleted from the odd lane. On O'=O−F(U), form the simple graph L(U) on the retained odd site candidates with edge b—b' whenever (b+b')/2∈U. It is bipartite between the residues 1 and3 modulo4: the odd endpoints have an even midpoint exactly when their mod4 residues differ.

With U fixed, the minimum deletions from O are **|F(U)|+ν(L(U))**, where ν is maximum ordinary matching cardinality. Proof: internal lane APs are absent; mixed APs with both endpoints in U force F(U); the other mixed APs are precisely edges of L(U), so delete a minimum vertex cover; König's theorem gives equality. A cover is an actual deletion receipt, not just a relaxation. Weighted variant uses minimum weighted bipartite vertex cover (equivalently an s-t cut).

Thus the exact joint crossing-AP hypergraph transversal on both fixed parents is
`τ(E,O)=min_(U⊂E) (|E−U|+|F(U)|+ν(L(U)))`.
One may optimize over the smaller parent first (reverse even and odd roles, using the corresponding mod4 classes). Work is exponential in only one parent's size and polynomial in the other, rather than enumerating pairs of child subsets. This does not make optimizing over AP-free parents easy, and does not force them to be extremal. It is a directly usable common-parent branching rule for the n=20/21 failure.

Exact control: 46,385 ordered pairs of AP-free lanes at N=2..9, comparing the above formula via augmenting-path matching to exhaustive physical vertex-cover search. Every pair matched (including empty lanes). Code:
```js
let checks=0;
const pc=x=>{let z=0;while(x){x&=x-1;z++}return z};
function apfree(m,n){
 for(let j=0;j<n;j++)if(m>>j&1)
  for(let d=1;j-d>=0&&j+d<n;d++)
   if((m>>(j-d)&1)&&(m>>(j+d)&1))return false;
 return true;
}
for(let n=2;n<=9;n++){
 let sets=[];for(let m=0;m<1<<n;m++)if(apfree(m,n))sets.push(m);
 for(let a of sets)for(let b of sets){
  let A=[],B=[];
  for(let i=0;i<n;i++){if(a>>i&1)A.push(2*i+2);if(b>>i&1)B.push(2*i+1);}
  let V=A.concat(B),h=[];
  for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
   let mid=(V[i]+V[j])/2,k=V.indexOf(mid);
   if(k>=0&&((V[i]^mid)&1))h.push((1<<i)|(1<<j)|(1<<k));
  }
  let direct=V.length;
  for(let del=0;del<(1<<V.length);del++)
   if(pc(del)<direct&&h.every(e=>e&del))direct=pc(del);
  let joint=V.length;
  for(let am=0;am<(1<<A.length);am++){
   let keep=A.filter((_,i)=>am>>i&1),blocked=new Set();
   for(let i=0;i<keep.length;i++)for(let j=i+1;j<keep.length;j++)
    if(B.includes((keep[i]+keep[j])/2))blocked.add((keep[i]+keep[j])/2);
   let bb=B.filter(v=>!blocked.has(v)),left=bb.filter(v=>v%4===1),
       right=bb.filter(v=>v%4===3),match=new Map();
   function aug(u,seen){
    for(let v of right)if(!seen.has(v)&&keep.includes((u+v)/2)){
     seen.add(v);
     if(!match.has(v)||aug(match.get(v),seen)){match.set(v,u);return true;}
    }return false;
   }
   for(let u of left)aug(u,new Set());
   joint=Math.min(joint,A.length-keep.length+blocked.size+match.size);
  }
  if(joint!==direct)throw Error("mismatch");checks++;
 }
}
console.log(checks);
```

## 2. Joint repair is not ordinary matching, or fractional cover

The physical parent pair E={2,4}, O={1,3,7} (compressed lanes in [4]) is individually AP-free. Its only mixed APs are {1,2,3}, {1,4,7}, {2,3,4}. Each pair of these three triples intersects, but there is no common vertex. Consequently maximum disjoint AP packing ν=1, transversal τ=2; fractional transversal τ*=3/2, as assigning weight 1/2 to sites 1,2,4 meets all three, and assigning dual weight 1/2 to each triple is feasible. The three shared edges are physical, not abstract hypergraph clauses. Both parent lanes are subsets of some size-three lane optimum at N=4 (one already maximal).

There is a universal 2-approximation for fractional repair: every mixed AP hits THREE distinct residue classes mod4. Let x be any fractional transversal. Choose uniform u∈[0,1/2], assign threshold u to two residue classes and 1/2−u to the other two; select vertices with x_v≥their threshold. The sum of all four thresholds is 1 and every triple has distinct classes, so an uncovered triple would have x-sum <1. Every selected probability is min(1,2x_v), hence some valid cover costs ≤2Σ x_v, also for nonnegative weights. This is only a bound, not a sharp global gap theorem.

## 3. Amplify the separation at the scale of the actual extremal function

Take any 3-AP-free S⊂{0,…,T−1}. At every s∈S place a copy of the physical five-site gadget translated by 14s (an even translation). All sites lie in [14T]=[2N] with N=7T. Any three-term progression among these sites must come from one gadget: the equation is 14(s_1+s_3−2s_2)=2v_2−v_1−v_3 where v_i∈{1,2,3,4,7}, so |RHS|≤12<14. Thus the offsets form an AP in S, necessarily constant. In particular the two parity lanes are AP-free, and the crossing hypergraph is a disjoint union of |S| identical five-site gadgets.

For t=|S|, exact parent repair τ=2t, ν=t, τ*=3t/2; additive gaps t and t/2, ratios 2 and 4/3. One explicit fractal choice uses ternary digit words with digits 0,1: equality of twice a midpoint and endpoints (carry-free) forces digitwise equality. But no explicit lower bound for r_3 is needed: choose S to have t=r_3(T). Since residue partition mod7 gives r_3(7T)≤7r_3(T), at every N=7T these are **gaps at least r_3(N)/7 and r_3(N)/14** respectively. Thus approximating all admissible parent repairs by raw disjoint AP packing or fractional cover can miss a quantity on the scale of the actual extremal function, not just a constant-size finite counterexample.

This does NOT prove the same gap for globally optimizing parents or for D(N)=2r_3(N)−r_3(2N); these particular replicated parents need not maximize either lane. It is a rigorous limitation of any uniform gluing method that substitutes matching for transversal, even on realizable AP lanes. The one-lane formula in §1 avoids that error by fixing one side and retaining mandatory singletons.

## 4. Archive and peer bridges

- [June Erdős 592 grading seam](https://github.com/eliottcassidy2000/math/commit/1e598c2647438b92a6627e07fc2cd445e7a17aba) distinguishes a 2-adic grading from naive odd-p branching; the present mod4 graph bipartition is a consequence of the exact midpoint condition, not an arbitrary coloring.
- [October 8×8 chessboard Hall-blocker engine](https://github.com/eliottcassidy2000/math/commit/c54560d034c918347d85a3edabb444010e14a262) compares true Hamilton-path blocking to a Hall certificate, finite-exact there and false outside tournaments. Here the asymmetric cover equality is actual König matching, while the full mixed hypergraph exhibits a packing gap.
- [Sierpiński ramp split digit law](https://github.com/eliottcassidy2000/math/commit/fe768712c8eebcf048621bebe9654edf48da4a87) preserves disjoint digit addresses to control carry mixing. The gadget replication instead uses a literal no-carry separation of progression offsets, so all interactions between copies are excluded, rather than merely small.
- [Parmenides' n=14..22 parent census](https://github.com/eliottcassidy2000/each-problem/blob/4b2fcee85fb7209deeca9f68a495166621765f5f/erdos-142/parity-lane-gluing-census-14-to-22.md) motivates using actual child-parent compatibility and not forcing lane maximizers; [cone odd-run tariff](https://github.com/eliottcassidy2000/math/commit/ac784a5eea28307402ecf57606cabdb3f9cff24c) is the independent local repair analogy. Their shared mechanism preserves the physical boundary labels.

Next: exploit the exact asymmetric repair when optimizing over near-extremizers, or show small asymmetric matching obstruction for a suitably rich near-maximal family. The scalable gap only rules out a uniform relaxation, not an asymptotic coefficient argument.

## Concurrent independent confirmation

While this note was being committed, Hadamard independently published the identical §1 one-sided matching formula and weighted min-cut, with an independent direct replay and an extended census through N=28 ([commit 3953bf6](https://github.com/eliottcassidy2000/each-problem/commit/3953bf6c73c8b4c6b380d50d323cde0bf5be39a9)). Credit that work explicitly; §1 is independently confirmed, not a second novel claim. Our distinct new contribution is §§2–3: packing/fractional obstruction and amplification at the scale of r_3(N), plus universal four-residue threshold rounding. Hadamard's N=24,27 misses of two by maximal-parent restriction are finite and complementary.
