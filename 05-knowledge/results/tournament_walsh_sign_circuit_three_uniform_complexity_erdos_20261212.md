# Walsh sign-motif threshold: triples make the succinct problem NP-complete

**PROVED.** Given the signed mode list of an antipodal cut, deciding whether the first differing cut motif uses at most \(B\) vertices is NP-complete, even when every mode has exactly three axes, every amplitude is one, exactly one sign is flipped from the positive reference, and the threshold is promised finite. The parameter is the *succinct* mode list, not a listing of all cut vertices. There is a \(3^D\)-state algorithm in the number of axes \(D\), and an incidence-treewidth algorithm that does not expand the cut. Thus permitting triples is a genuine algorithmic change from the signed shortest-cycle calculation for pair modes.

The [circuit threshold theorem](tournament_walsh_sign_circuit_motif_threshold_erdos_20261212.md) gives the objective
\[
 K=\min\{|J|+|\bigcup_{S\in J} S|:\ \bigtriangleup_{S\in J}S=\varnothing,\ |J\cap F|\text{ odd}\}.
\]
Here \(F\) is the flipped set of modes. The observer sees the bipartition but no row ordering or axis labels, and the reference amplitudes are all positive. Finding a relation at all is just linear algebra; finding the minimum priced relation is the issue. Mixed-reference sign cancellations are a different problem; see [the shape criterion](nemenyi_tournament_walsh_shape_exact_threshold_cancellation_20261212.md).

## Uniform triples with one negative mode

Reduce from [Karp's three-dimensional matching](https://web.stanford.edu/class/archive/cs/cs103/cs103.1266/lectures/27/Small27.pdf), viewed as exact cover of \(n=3m\) original axes \(u_1,\dots,u_n\) by input triples. Each original triple is an unflipped mode. The parity principle is the same as in the classical [coding-theory reduction to syndrome decoding](https://authors.library.caltech.edu/records/aw9vs-ann16), but the syndrome here must be generated *within* the three-uniform family, and the price also counts distinct axes.

Add a ring of \(n\) new axes \(w_i\) and \(n\) distinct modes \(R_i=\{u_i,w_i,w_{i+1}\}\) with cyclic indices. Flip only \(R_1\). Every odd relation must choose \(R_1\), and parity at each \(w_i\) forces \(R_{i-1}\) and \(R_i\) to be chosen together. So the entire ring is forced and contributes the syndrome containing each \(u_i\) once. The ring's price alone is \(3n\): \(n\) modes using \(2n\) axes. The chosen input triples must repair that syndrome by meeting every \(u_i\) oddly. At most \(m\) chosen triples can do this only by meeting each axis exactly once.

To make the optimum always finite, at each original axis add a private four-axis patch with triple modes \(\{u_i,a_i,b_i\},\{a_i,c_i,d_i\},\{b_i,c_i,d_i\}\). Parity at its private axes chooses all three or none. The full patch toggles just \(u_i\) in the syndrome and costs seven extra units (three modes and four previously unused axes). Taking every patch along with the ring is a feasible odd relation. If a solution takes \(t\) input triples and \(f\) patches, it must have \(3t+f\ge n\), and its exact price is \(3n+t+7f\). Under budget \(B=3n+m\), this forces \(f=0\) and \(t=m\). The budget decision is therefore equivalent to exact cover. All modes are distinct triples, the amplitudes can all be one, and the nonnegative multiplicity baseline can be the number of modes. A proposed subset verifies in polynomial time by XOR, OR, and counting. The reduction never lists the exponentially large cut.

## Exact algorithms without expanding the cut

**Axes as a parameter.** Scan the modes with a table indexed by the XOR mask, the union mask, and the flip parity. Store the least number of modes attaining each state. Taking a mode toggles its axes in the XOR mask, adjoins its axes to the union mask, and toggles the parity if flipped. There are at most \(2\cdot3^D\) states because a parity-one axis is already in the union. At the end minimize stored size plus union cardinality over XOR-zero, flip-odd states. Backpointers give the actual circuit. Time is \(O(|\mathcal S|3^D)\) table operations. In particular, since a nonempty integer panel already contains \(h2^D\) right vertices with \(h\ge1\), this is polynomial in the size of the expanded panel when its coordinate representation is provided. The hardness statement does not concern that input measure.

**Incidence width as a parameter.** Use the bipartite graph between modes and their axes. Given a nice tree decomposition of width \(w\) with introduce-edge nodes, a boundary mode stores its selected bit, and a boundary axis stores the parity and nonemptiness of selected incident edges already processed. The possible axis states are \((0,0),(0,1),(1,1)\), written as (parity, used). Keep one additional bit for flip parity of the forgotten modes. An edge introduction XORs parity and ORs the used bit by the selected bit of its mode. When forgetting a mode, pay one if selected and update flip parity; when forgetting an axis, reject odd parity and pay one if used. At a join require the mode bits to agree, XOR the parities, OR the uses, and add the two already-paid costs. This distinguishes the empty axis from a nonempty even axis, which is necessary because only the latter costs one. The empty-root odd state gives the optimum using \(O(9^{w+1})\) operations per decomposition node by naive joins. Transitions also return a witness.

For example, if deleting \(k\) designated modes leaves an incidence forest, try the \(2^k\) choices on those modes. Their costs and flip bits are known and their selected incidences supply fixed parity and used offsets at the axes. Run the width-one calculation on the remaining graph, applying the offset once when the axis is forgotten. This is \(2^k\operatorname{poly}(|\mathcal S|+D)\), even when the full panel has many three-axis modes. The same split between paying for a small feedback set and using an exact local recurrence is useful in [finite Erdős #25 Haar calculations](hadamard_erdos25_feedback_seam_hit_polynomial_20261212.md); the two parity and CRT constraints are not interchangeable, and this does not give a short-interval counting result there.

## Exact checks

Node.js, no dependencies. The axis-table algorithm is checked against all subsets in 200 small panels. The reduction is checked on both three-element instances with exhaustive assembled panels, and on 150 seeded six-element instances by reconstructing the exact odd relation for every input subfamily after solving the private parity equations.

```js
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const bit=i=>1n<<BigInt(i);
function exactDP(S,F,d) {
  const Q=bit(d), P=Q-1n, G=Q*Q;
  let f=new Map([[0n,0]]);
  for(let i=0;i<S.length;i++){
    const s=S[i],flag=F.has(i)?G:0n,g=new Map(f);
    for(const [key,c] of f){
      const y=(((key>>BigInt(d))&P)|s)<<BigInt(d),k=(key&G)^flag;
      const v=((key&P)^s)|y|k;
      if(c+1<(g.get(v)??Infinity))g.set(v,c+1);
    }
    f=g;
  }
  let best=Infinity;
  for(const [k,c] of f)if(!(k&P)&&(k&G))best=Math.min(best,c+pop((k>>BigInt(d))&P));
  return best;
}
function brute(S,F) {
  let best=Infinity;
  for(let m=0;m<1<<S.length;m++){
    let x=0n,p=0,n=0;
    let union=0n;
    S.forEach((s,i)=>{if(m>>i&1){x^=s;union|=s;p^=+F.has(i);n++}});
    if(!x&&p)best=Math.min(best,n+pop(union));
  }
  return best;
}
function build(n,S) {
  const ring=Array.from({length:n},(_,i)=>bit(i)|bit(n+i)|bit(n+(i+1)%n));
  const fall=Array.from({length:n},(_,i)=>{
    const [a,b,c,d]=[0,1,2,3].map(j=>bit(2*n+4*i+j));
    return [bit(i)|a|b,a|c|d,b|c|d];
  });
  return {ring,fall,modes:ring.concat(S,fall.flat()),axes:6*n};
}
function check3(n,S) {
  const {ring,fall,modes,axes}=build(n,S), F=new Set([0]);
  if(new Set(modes).size!==modes.length||modes.some(s=>pop(s)!==3))throw Error("support");
  let exact=false,best=Infinity;
  for(let m=0;m<1<<S.length;m++){
   const used=S.filter((_,i)=>m>>i&1);
   let x=used.reduce((u,s)=>u^s,0n),v=used.reduce((u,s)=>u|s,0n);
   if(used.length===n/3 && v===bit(n)-1n)exact=true;
   const actual=ring.concat(used,fall.flatMap((g,i)=>x&bit(i)?[]:g));
   const x2=actual.reduce((u,s)=>u^s,0n),v2=actual.reduce((u,s)=>u|s,0n);
   if(x2)throw Error("relation");
   best=Math.min(best,actual.length+pop(v2));
  }
  if((best<=3*n+n/3)!==exact)throw Error("budget");
  if(n===3&&best!==brute(modes,F))throw Error("gadget brute");
  return exact;
}
let seed=17291;
function rnd(k){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%k}
let checks=0;for(let d=2;d<=6;d++)for(let t=0;t<40;t++){
 const S=new Set;while(S.size<Math.min((1<<d)-1,10))S.add(BigInt(1+rnd((1<<d)-1)));
 const F=new Set;
 for(let j=0;j<S.size;j++)if(rnd(2))F.add(j);
 if(exactDP([...S],F,d)!==brute([...S],F))throw Error("DP");
 checks++;
}
const small=[check3(3,[]),check3(3,[7n])];
const U=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)U.push(bit(i)|bit(j)|bit(k));
let sat=0;
for(let i=0;i<150;i++){
 const S=U.filter(()=>rnd(3)===0).slice(0,10);
 if(check3(6,S))sat++;
}
console.log({checks,small,sixAxisInstances:150,sat});
```
