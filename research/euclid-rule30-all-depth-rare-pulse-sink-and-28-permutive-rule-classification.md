# Every edge-permutive elementary CA has one rare-pulse sink component: Rule30 stable periods diverge

2026-12-22. This removes the unique sink hypothesis from the [rare-one stationary exponent theorem](https://github.com/eliottcassidy2000/math/blob/c6025df4fe617ba6ed52cc6878ea756e14602939/research/euclid-rule30-rare-noise-arborescence-exponent-and-gilbreath-pascal-spectrum.md) for all sixteen left-permutive elementary tables (and, by reflection, all 28 rules permutive in at least one edge). It concerns the directional inverse register with iid raw drive, not the single-impulse vertical center column.

## 1. The pair lifting lemma

A left-permutive elementary table has the form x XOR f(y,z), with f any Boolean function on 2 bits. Encode s=2y+z and G_b(s)=2(b XOR f(s))+floor(s/2). A depth-k register cascades these gates. At each layer the output is permutive in its input. Hence the full physical register S_k is irreducible under the two raw letters: choose any desired top history of length 2k using output feedback; the history determines the stack by successive application of the direct local equation. This also proves that all raw-zero cycles are physically initialized.

Write C_k for the directed graph on raw-zero cycles with an arc for each phase choice, followed by precisely one raw 1 and then raw zeros until a cycle. Forgetting the last layer is a projection C_k→C_(k−1) with the following **path-lifting property**: every phase of a base cycle occurs in each upstairs cycle over it, so every base arc has some upstairs arc out of each lift, projecting to that base arc. Thus any sink SCC upstairs projects onto some sink SCC downstairs; if downstairs has only one sink SCC, every upstairs sink projects onto the whole of it. This is the essential graph argument, not an assumption of synchronization on common raw zero.

For distinct lifts over a base cycle, align the lower phase. The two last-layer states are distinct at every time around the joint periodic orbit (otherwise the full states coalesce). They follow identical inputs. If at some phase, replacing the next input by its opposite makes their states equal either immediately or after one further common arbitrary input, we call that arc vulnerable. A physical single raw pulse flips the next input to the final layer by permutivity, and lower states remain identical between the two lifts after the pulse. Their final stacks therefore become equal. If the two cycles were in distinct sink SCCs, this is impossible.

## 2. Six-state exact table for all nonlinear rules

Index the six distinct unordered pairs by 01,02,03,12,13,23. For a pair P and ordinary input b, delete its edge if the ordinary transition merges or the opposite input merges immediately or leads to a pair which merges under BOTH possible next letters. Surviving closed walks are exactly the periodic pair motions which do not have a vulnerable arc. The following table lists ALL simple closed walks' input strings (up to the trivial repeated state; these nonlinear cases each have only a single loop label). Rule number uses the conventional x,y,z bits in descending order, f table encoded as bit mask.

| f mask | Wolfram rule | input on any closed walk avoiding vulnerability |
|---:|---:|---|
|1|225|1|
|2|210|0|
|4|180|1|
|7|135|1|
|8|120|0|
|11|75|0|
|13|45|1|
|14|30|0|

In particular every distinct pair over a NONCONSTANT parent necklace has a vulnerable phase, for every nonlinear left-permutive rule. To illustrate Rule30 directly, G0=(0,2,3,3), G1=(2,0,1,1). The pair 23 cannot appear immediately before a normal step since either letter merges it. A pair cycle avoiding 12 and13 consists eventually only of 02 or03 and must have constant input0. Otherwise at a phase with pair12 or13, the normal input must be1 (0 would go to23 and then merge); flip it to0 and the next common letter merges. This proves the pair claim with no period bound.

The displayed six-vertex table is exhaustive: enumerate each simple cycle of at most six vertices in the surviving graph, keeping both labels for parallel arcs. Any closed walk decomposes into simple cycles; since every simple cycle in a row has the same single-letter label, every nonvulnerable periodic input in that row is constant.

## 3. Close every nonlinear rule's base exceptions

At depth1 inspect the two maps on four states. Four masks 1,2,7,11 have a unique sink SCC which contains a nonconstant cycle (periods 3,2,3,2 respectively). For depth k>1, every hypothetical sink upstairs projects to every cycle of the unique sink below by the lifting lemma. By iterating projection, it projects to that nonconstant depth-one cycle. So the lower sink contains a nonconstant top necklace (a constant top output cannot project to a nonconstant lower word). Choose that parent; any two hypothetical different sink SCCs lift it, then the vulnerable arc merges their lifts. Induction gives uniqueness.

The other four masks:

* f=4 (rule180): depth1 sink constant0 and G0 has only one cycle, fixed0. Its unique lift is constant0. Inductively only that lift can be a sink, so unique at every depth.
* f=8 (rule120): depth1 sink constant0, with two lifts under constant0, namely fixed0 and fixed3. Under a single raw pulse, from a constant0 lower stack the output is exactly one 1 followed by zeros (G1(0)=2,G0(2)=1,G0(1)=0), so both possible upper fixed phases merge into 0. Thus the all-zero stack is always the unique sink cycle. This is not true of Rule30.
* f=13 (rule45): depth1 sink constant1 (state3), with two lifts at depth2, stack3 fixed and stack7↔11 (base-4 encoding lower digit first). Starting at 3,7,11, one raw1 followed by zeros enters the same cycle 7↔11; traces respectively 3,9,12,6,11; 7,1,8,6,11; 11,13,12,6,11. Hence depth2 sink nonconstant and the pair argument applies to all higher depths.
* f=14 (rule30): depth1 unique sink state3, constant1. It has just one lift, period3 (states3,11,7). So depth2 sink nonconstant and induction applies to all higher depths.

This proves every nonlinear case, not merely the finite census. A singleton sink SCC may contain multiple cycles; uniqueness of the component does NOT assert a single cycle at every depth.

## 4. Affine rules: the exact invariant projection

The other eight f are affine. The two full stack transitions T_b are affine on the physical affine state space (the direct initializer is affine). They share the same linear part A. Choose integer M large enough and divisible by all raw-zero periods, so ρ=T0^M is an affine idempotent onto the set of periodic raw-zero states. The fibers of ρ are preserved by each T_b: if A^M(s−s')=0 then A^(M+1)(s−s')=0. Thus ρT_b=ρT_bρ. Full irreducibility implies the projected two-letter graph is irreducible. On the projected set T0 is a permutation; collapsing its cycles gives precisely C_k (use T1 then T0 long enough). Therefore in the affine case C_k is itself strongly connected. One unique sink SCC, consisting of ALL raw-zero cycles.

There are sixteen left-permutive and sixteen right-permutive tables, intersecting in four bipermutive ones. Right reflection exchanges directional registers; hence the all-depth unique rare-pulse sink component theorem holds for their union of 28 of the 256 elementary rules. Non-edge-permutive rules require different proof mechanisms.

## 5. Consequences for rare-noise Rule30

The exact stationary exponent from the [preceding theorem](https://github.com/eliottcassidy2000/math/blob/c6025df4fe617ba6ed52cc6878ea756e14602939/research/euclid-rule30-rare-noise-arborescence-exponent-and-gilbreath-pascal-spectrum.md) now holds at EVERY depth: find any cycle of the unique sink SCC then count the shortest number of raw-one edges leaving transient states, adding one if the target is transient. No unproved uniqueness assumption remains.

More: **the minimum period of stochastically stable cycles tends to infinity.** In Rule30 the bottom layer under one raw pulse from either zero-drive cycle settles to state3, so every cycle in the sink has bottom periodic output 1. Equivalently its top necklace z has F^k(z)=0 but F^(k−1)(z)=1. Thus its first zero-hit depth is exactly k, and no stable top necklace at different depths is the same. There are only finitely many necklaces of bounded period. Along a compatible inverse chain of sink cycles (which exists because projection of each sink SCC onto its predecessor is surjective), the periods stay or double after the initial 1→3 step by the known rank-two lift lemma. Therefore every allowed period 3·2^a occurs on some stochastically stable cycle, and all sufficiently deep stable cycles have period above any fixed bound. This is stronger than existence of arbitrarily long raw-zero cycles anywhere in the physical state space. It does not assert how often the periods double, that the unique sink SCC is one cycle, or that the central impulse sequence is nonperiodic.

## 6. Replay and archive mechanisms

The exhaustive pair table and a literal modest all-16 finite physical graph check through k6 are included below. The theorem itself works for every finite k. It avoids a fresh depth-5000 full-stack computation entirely.

```js
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],key=(a,b)=>a<b?4*a+b:4*b+a;
function info(f){const G=(y,s)=>2*(y^((f>>s)&1))+(s>>1),pair=(i,y)=>{let [a,b]=pairs[i],c=G(y,a),d=G(y,b);return c===d?-1:pairs.findIndex(([e,g])=>key(e,g)===key(c,d))};let table=pairs.map((_,i)=>[pair(i,0),pair(i,1)]),bad=table.map((ar,i)=>ar.map((j,y)=>j>=0&&!(ar[1-y]<0||table[ar[1-y]].every(k=>k<0))?j:-1));let cyc=[];for(let i=0;i<6;i++){function walk(j,path,labs){for(let b=0;b<2;b++){let k=bad[j][b];if(k<0)continue;if(k===i)cyc.push(labs+b);else if(!path.includes(k))walk(k,[...path,k],labs+b)}}walk(i,[i],"")}
let base=[0,1,2,3].map(s=>{let path=[],i=s;while(!path.includes(i)){path.push(i);i=G(0,i)}let w=path.slice(path.indexOf(i));return Math.min(...w)}),roots=[...new Set(base)],A=roots.map(i=>{let s=i,q=[];while(!q.includes(s)){q.push(s);s=G(0,s)}return [...new Set(q.map(j=>base[G(1,j)]))]});return {f,rule:Array.from({length:8},(_,i)=>((i>>2)^((f>>(i&3))&1))<<i).reduce((a,b)=>a+b,0),nonlinear:[0,1,2,3].reduce((a,i)=>a^((f>>i)&1),0),badCycles:[...new Set(cyc)].sort(),base:roots,A,table}}
console.log(Array.from({length:16},(_,f)=>info(f)));
```

```js
function graph(k,f){let states=[0],U=new Map([[0,0]]),T=[[],[]];const G=(b,s)=>2*(b^((f>>s)&1))+(s>>1);for(let i=0;i<states.length;i++)for(let b=0;b<2;b++){let s=states[i],v=0,y=b;for(let j=0;j<k;j++){let z=G(y,(s>>>(2*j))&3);v|=z<<(2*j);y=z>>1}if(!U.has(v)){U.set(v,states.length);states.push(v)}T[b].push(U.get(v))}return {states,T}}
function data(k,f){let {states,T}=graph(k,f),C=Array(states.length).fill(-1),L=[];for(let i=0;i<states.length;i++)if(C[i]<0){let a=[],s=i,m=new Map;while(C[s]<0&&!m.has(s)){m.set(s,a.length);a.push(s);s=T[0][s]}let c=C[s];if(c<0){c=L.length;L.push(a.slice(m.get(s)))}for(let j of a)C[j]=c}
let A=L.map(a=>[...new Set(a.map(s=>C[T[1][s]]))]),rev=L.map(()=>[]);A.forEach((a,i)=>a.forEach(j=>rev[j].push(i)));
function reach(A,i){let s=new Set([i]),q=[i];for(let j of q)for(let v of A[j])if(!s.has(v)){s.add(v);q.push(v)}return s}
let done=new Set,sinks=[];for(let i=0;i<L.length;i++)if(!done.has(i)){let s=reach(A,i),t=reach(rev,i),a=[...s].filter(j=>t.has(j));a.forEach(j=>done.add(j));if(a.length===s.size)sinks.push(a)}
return {n:states.length,cycles:L.length,sinks:sinks.length,sizes:sinks.map(a=>a.length).sort((a,b)=>a-b),periods:sinks.map(a=>[...new Set(a.map(i=>L[i].length))])}}
let out=[];for(let f=0;f<16;f++){let a=[];for(let k=1;k<=6;k++)a.push(data(k,f));out.push({f,a})}console.log(out);
```

* [Adjacent parity quotient source card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-parity-quotient-rigidity-in-elementary-rules.md) warns that integer Gilbreath parity and Rule30 are different quotients. Our pair projection is from one inverse register depth to the preceding depth, not adjacent XOR.
* [Rule30 eight-way Collatz rank mergers](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/rule30-rank-mergers.md) preserves marked paired reads rather than scalar cardinalities; here retaining the unordered pair is exactly enough for a pulse vulnerability proof.
* [Third-rim-bit six-bit composable packet](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/rule30-third-rim-bit-six-bit-composable-packet.md) motivates retaining the incoming mark when applying a common transition. Here the rare perturbation has the same lower mark on both candidate sheets, which is why it really merges.
* [November uniform capped metagraph families](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/uniform_return_metagraph_20261111/metagraph/FAMILIES.md) keeps an actual SCC word beyond its scalar cap; our sink component projects surjectively rather than just an equal-size SCC census.
* [Shannon's two-sheet gapped mask and forced collapse](https://github.com/eliottcassidy2000/math/blob/2388e50b82c5af8c8a43ed5a52b66dbbc69493b9/research/shannon-rule30-doubling-seam-gapped-mask-fibers-and-forced-collapse.md) and Hardy's run grammar motivated the decisive vulnerability check. This separates a single-pulse sink from the entire inverse-lift tree.

Next exact obligations: characterize when the unique sink component contains more than one cycle in Rule30, and derive a uniform lower bound on the rare-zero exponent from the actual bottom reset history rather than a fitted ceil(k/2) law. Rule30 center prizes, Gilbreath, Collatz, and numbered Erdős problems remain open.
