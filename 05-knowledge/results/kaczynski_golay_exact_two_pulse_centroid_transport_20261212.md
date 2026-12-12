# Two cancelling Golay carries are not interchangeable: exact amplitude budgets

[Euler's cocycle metric](https://github.com/eliottcassidy2000/math/commit/24c50a2500c84d30d885aadaef10da63ecfa9e34) counts nonzero local carries, not [the number of intermediate off-center outputs](./kaczynski_golay_pair_bracketing_exact_centroid_repair_budget_20261212.md). Every centered triple can use exactly two carries. Those carries must be opposite in Z/23 because their sum telescopes to the root centroid. But **which opposite pair** can be used matters: one centered triple orbit admits only two of eleven unsigned amplitudes, another admits four, another six, and four admit all eleven. The identity takes exactly fourteen pair factors with any chosen pair of opposite nonzero carries.

## Exact prescribed two-pulse transport

Use the exponent of the primitive pair z=ζ+ζ^(−1), as in the [pair word metric](./kaczynski_golay_centered_pair_word_metric_and_bracketing_barrier_20261212.md). Its translation coordinate is 10 mod 23. If R(j) is the stored exponent of the unique decoded-centered representative of j mod 89, the centroid of exponent e is

    c(e) = 10(e−R(e mod 89)) mod 23.

Indeed the exponent difference is a multiple of 89, so z to that power lies on the translation line. At a binary join e=(i+j) mod2047 the local carry is c(e)−c(i)−c(j). Its sum over all internal joins of a tree is c(root), since every pair-generator leaf has centroid zero.

For a fixed amplitude a∈{1,...,11}, use states (e,S) with S a subset of {+,−}, recording exactly which of the +a and −a carries have occurred; any other nonzero carry is forbidden. The eleven power-of-two exponents are leaves in state S=∅, at cost one leaf each. A join uses disjoint flags from its two subtrees, then adds its own flag if the local carry is +a or −a (never twice). The cost is the sum of the two leaf counts. Label setting is exact: both children of any nonempty binary join have strictly fewer leaves than the parent, so when settling the currently cheapest open state, a better derivation would already have had both children settled. This computes the minimum over **all** positive word lengths and bracketings, with no cutoff. A missing state is a genuine impossibility for the prescribed pulse pair.

The centered representatives are the same as in the pair word metric. The entries are minimum leaf counts for exactly two nonzero carries, +a and −a; a dot means impossible.

| exponent | a=1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 14 | 14 | 14 | 14 | 14 | 14 | 14 | 14 | 14 | 14 | 14 |
| 1151 | 13 | · | · | · | · | · | · | 14 | · | · | · |
| 1008 | 18 | 20 | 6 | 22 | 19 | 14 | 15 | 10 | 17 | 6 | 16 |
| 79 | 16 | 18 | 11 | 6 | 17 | 23 | 7 | 7 | 15 | 19 | 11 |
| 1415 | 6 | 16 | · | · | 10 | · | 14 | · | · | · | · |
| 1917 | 12 | 14 | 17 | 16 | 13 | 19 | 20 | 18 | 22 | 15 | 21 |
| 177 | 10 | 15 | 6 | · | · | 17 | · | 11 | 5 | · | · |
| 1 | 13 | 12 | 5 | 11 | 7 | 4 | 9 | 10 | 8 | 6 | 3 |
| 1939 | 7 | 15 | 14 | 17 | 11 | 7 | 21 | 19 | 23 | 16 | 7 |

Frobenius doubles both the exponent modulo 2047 and the signed carry modulo 23. Thus the table recovers every other root by rotating the unsigned amplitude labels accordingly. A fixed amplitude reaches 68 centered roots with exactly two pulses (including the identity and all pair roots); varying the amplitude covers all 89. In particular two-carry feasibility alone forgets which boundary transport is legal.

## Runnable certificate

Use the field and centered exponent initialization from the [shortest-word repair replay](./kaczynski_golay_pair_bracketing_exact_centroid_repair_budget_20261212.md): M=2047 and Z the set of centered exponent addresses. The following is the remaining computation. For each amplitude it settles 139 reachable states: 11 without a carry, **58 with the square single pulse and only 2 with the nonsquare single pulse**, and 68 with both signs. Thus the binary carry rails are sharply asymmetric before the two signs cancel.

```js
const mod=x=>(x%23+23)%23,R=new Map([...Z].map(e=>[e%89,e]));
const c=Array.from({length:M},(_,e)=>mod(10*(e-R.get(e%89))));
const reps=[0,1151,1008,79,1415,1917,177,1,1939];
const table=reps.map(()=>[]);
for(let amp=1;amp<=11;amp++){
  const D=Array(4*M).fill(Infinity),pending=new Set(),done=[],settled=new Set();
  for(let i=0;i<11;i++){D[1<<i]=1;pending.add(1<<i);}
  while(pending.size){
    let x=-1;for(const u of pending)if(x<0||D[u]<D[x])x=u;
    pending.delete(x);done.push(x);settled.add(x);
    for(const y of done){
      const i=x%M,j=y%M,a=x/M|0,b=y/M|0;
      if(a&b)continue;
      const e=(i+j)%M,h=mod(c[e]-c[i]-c[j]);
      const bit=h===0?0:h===amp?1:h===23-amp?2:-1;
      if(bit<0||(bit&(a|b)))continue;
      const w=(a|b|bit)*M+e, v=D[x]+D[y];
      if(v<D[w]){
        if(settled.has(w))throw Error("label setting");
        D[w]=v;pending.add(w);
      }
    }
  }
  const sizes=[0,0,0,0];for(const x of done)sizes[x/M|0]++;
  const square=Array.from({length:11},(_,j)=>mod((j+1)**2)).includes(amp);
  if(sizes.join()!==(square?"11,58,2,68":"11,2,58,68"))throw Error(sizes.join());
  for(let i=0;i<reps.length;i++){
    const r=D[3*M+reps[i]];
    table[i].push(Number.isFinite(r)?r:null);
  }
}
console.log(table);
```

This is a finite torsion seam, not a construction of an absolute shtuka. Archive lenses: [the signed integral 89/11 comparison](./absolute_golden_11_89_square_frame_trace_jets_20261209.md) separates a compatible local sign from a compatible joint mark; [the exact CRT height repair](./kaczynski_integral_crt_height_gaps_unit_twists_225_20261212.md) similarly tracks allowed routes rather than a scalar cost alone; [the joint Darby normalization](./kaczynski_erdos592_darby_joint_six_lengths_and_exterior_monoids_20261212.md) uses a different local inverse whose sign and itinerary must survive a compound interface.
