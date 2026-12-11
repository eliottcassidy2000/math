# The width-plus-two Rule 30 tournament has a dyadic extension boundary

S281, Dec 11, 2026. This concerns the [width-plus-two Rule 30 tower](fermat_rule30_nested_odd_tournament_20261211.md) with seed triangle, then pairs \(x_t,y_t\) in birth order. It is not the separate folded two-wing model or the center-bit problem. Previously [the infinite bulk was shown rigid](fermat_rule30_unpointed_tournament_rigidity_20261211.md). Its recurrent one-point views nevertheless carry an exact adding machine.

Index old vertices by birth-order slot \(d=0,1,\ldots\). For \(t\) large enough that the vertex at \(d\) is old, its arc into \(x_t\) is the left-justified Rule 30 bit \(E_d(t)\): 1 means old beats new data vertex. Write \(P_D\) for the least eventual common period of \(E_0,\ldots,E_D\), and \(r(D)=\log_2 P_D\). The eventual periodicity and the doubling criterion are [Rowland's left-edge facts](https://content.wolfram.com/sites/13/2023/02/16-3-4.pdf); unboundedness on this side is [Nersissian's reflected backward-profile theorem](https://arxiv.org/html/2609.25077v1#S4.SS2), not the faster lower bound for the opposite edge.

**Exact profiles.** For all sufficiently late \(t\), the orientation word from slots \(0,\ldots,D\) into \(x_t\) determines, and is determined by, \(t\bmod P_D\). There are precisely \(P_D\) late data types; each occurs with density \(1/P_D\) among the data vertices. There is also one distinct marker type: every late marker beats every old slot, whereas slot 0 beats every later data vertex.

**Exact number of free arc bits.** Let \(d_j\) be the first slot where \(P_D\) reaches \(2^j\), starting with \(j=1\). The slots \(d_1,\ldots,d_{r(D)}\) are shattered by late data vertices: each bit vector occurs on exactly one time residue. No larger subset of the prefix can be shattered by late data types. In the limiting uniform data law these record arcs are independent fair bits, while all the other arcs are functions of them. For the first four records the slots are \(3,8,29,400\) (zero-based).

**First disagreement recovers the time gap.** Given distinct times \(s,t\), if both are past the settling time of the prefix through \(d_{j+1}\) and \(\nu_2(t-s)=j\), the first differing old arc is exactly slot \(d_{j+1}\). This is a distance read from extension types, rather than a symmetry of the bulk tournament.

## Why the record vertices code the time bits

In the left frame the recurrence is
\[
 E_d(t+1)=E_{d-2}(t)\oplus(E_{d-1}(t)\lor E_d(t)).
\]
Beyond a finite time suppose the earlier prefix has period \(P\). If the preceding diagonal \(d-1\) is not identically zero on the settled cycle, a step with \(E_{d-1}=1\) resets \(E_d\), independently of its old value. The \(P\)-step return map is constant in that case, so the eventual prefix period does not increase. If the preceding diagonal is zero, \(E_d\) integrates the bit \(E_{d-2}\) by XOR. Over a block of \(P\) consecutive steps, its return is either unchanged or complemented, with the same choice at every time phase by periodicity of \(E_{d-2}\). Consequently the only new period is \(2P\), with the strong identity
\[
 E_{d_j}(t+2^{j-1})=1-E_{d_j}(t)
\]
in the settled law. Lower-index columns do not change under that translation. Thus each residue class below a record has exactly two children, separated by the new arc. Induction gives the Boolean bijection on record bits (ordinary dyadic digits up to a prefix-dependent binary change of coordinates). It also proves the first-disagreement rule.

## An intrinsic space at infinity

Take the compatible orientation profiles to all finite birth prefixes that occur arbitrarily late. This can equally be defined by pointwise limits in \(\{0,1\}^{V}\) along distinct vertices: a candidate all of whose finite restrictions recur is realized by a diagonal subsequence. The data part is the inverse limit \(\varprojlim_D\mathbb Z/P_D\), hence canonically the dyadic integers once the birth clock is fixed. Advancing time by one on these types is the odometer; it need not extend to a tournament automorphism. As a topological space including both kinds of vertices, the boundary is \(\mathbb Z_2\) and one isolated marker point. On successive finite stages the empirical distribution of vertex views tends to half Haar on the data component and half mass at the marker point (on every finite set ignore the finitely many vertices that cannot be later than its slots).

There are not two independent clocks at the two ends. Let \(Q\) be the pure period of a fixed right-frame prefix, and \(P\) the eventual period of a fixed left-frame prefix. Both are powers of two; right injectivity on its cycle is immediate from [the triangular right update](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md). In the tournament, the right-frame arcs use the newest old slots at fixed offset from the row's right edge. Looking at a late uniformly sampled stage, the two prefix words jointly take precisely \(\max(P,Q)\) values with equal probabilities. Each word reads its own residue of the same time, so the mutual information is exactly \(\log_2\min(P,Q)\) bits in the limiting sampling law. In particular one can recover the smaller-period packet from the larger one. This does not imply a similar result for a moving-depth center bit, and it does not settle arbitrary infinite-complement self-embeddings.

## Independent finite replay

The finite left-prefix recurrence is deterministic. At depth 420 its exact orbit first repeats with cycle onset 523 and period 16. Direct cycle checks below verify the record-complement and all 421 projected profile counts, not just individual column periods.

~~~js
const N=421, mask=(1n<<BigInt(N))-1n;
let a=1n;const seen=new Map(),rows=[];
while(!seen.has(a)){seen.set(a,rows.length);rows.push(a);a=((a<<2n)^(a<<1n|a))&mask;}
const start=seen.get(a), cycle=rows.slice(start), records=[];
let p=1;
for(let d=0;d<N;d++){
 const m=(1n<<BigInt(d+1))-1n;
 let q=1;while(!cycle.every((s,i)=>(s&m)===(cycle[(i+q)%cycle.length]&m)))q*=2;
 if(q>p){
  if(q!==2*p)throw Error("nonbinary record");
  if(!cycle.every((s,i)=>((s^cycle[(i+p)%cycle.length])>>BigInt(d)&1n)===1n))throw Error("complement");
  p=q;records.push(d);
 }
 const pattern=new Set(cycle.map(s=>String(s&m)));
 if(pattern.size!==q)throw Error("prefix not injective");
 const key=new Set(cycle.map(s=>records.map(i=>Number(s>>BigInt(i)&1n)).join("")));
 if(key.size!==q)throw Error("record labels");
}
if(String(records)!=="3,8,29,400"||p!==16)throw Error("record check");
console.log({start,period:p,records,prefixes:N});
~~~
