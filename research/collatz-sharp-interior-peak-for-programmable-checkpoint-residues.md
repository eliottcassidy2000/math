# The sharp interior peak for programmable Collatz checkpoint residues

**Both shortcut rails.** Fix a modulus M coprime to 6, any finite sequence of named residues a_0,...,a_r modulo M with r≥1, and any ε>0. There are arbitrarily large seeds n with a genuine nonrepeating orbit segment and strictly increasing checkpoints in [n,(1+ε)n] with these residues in order. Each block stays strictly above its own starting height at every positive time; the **entire** segment stays below (3+ε)n. This extends [the unmarked near-return construction](https://github.com/eliottcassidy2000/math/blob/aaaf1eb8a3f3b267999cadb667723d08d0e244d4/research/collatz-unmarked-near-returns-do-not-force-neutral-seed.md), where the interior peak was not bounded. No fixed factor ρ<3 works with arbitrarily tight late returns, even without any residue condition. No claim at equality.

## Constructive upper bound

Write E(x)=x/2, O(x)=(3x+s)/2, s=±1. A word's bare slope deletes the additive carry. Let α=log_3 2 and write r_j=ceil(jα)−jα for j≥1, r_0=0. The mechanical word with cumulative odd count ceil(jα) has bare prefix slopes 3^r_j, hence all its positive-time prefixes have slope in (1,3). This uses the archived [Sturmian circle](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/01-canon/theorems/THM-4717-sturmian-circles-of-the-collatz-map-explicit-three-smooth-ladder-golden-circle-and-the-critical-slope.md) idea, but uses integer parity cylinders, not rational cycles.

Choose η positive and smaller than α and 1−α. Whenever 0<r_j<η, the moves at j,j+1 are E,O in chronological order: r_(j−1)=r_j+α, r_(j+1)=r_j+1−α. Swapping the pair to O,E increases just the j-th bare log height by 1. These pairs are disjoint, since the next r is larger than η. All altered prefixes therefore stay between 1 and 3^(1+η) in bare slope. The pair endpoint changes by −s/4, with the same pair slope 3/4. Each swap adds a unit modulo M at the terminal checkpoint, because the rest of the word has slope a unit modulo M. Contributions add even under simultaneous swaps; all the swapped blocks have the same slopes.

After selecting M−1 disjoint eligible pairs (none needed for M=1), choose a later length t with r_t>0 arbitrarily small, by density of the irrational rotation. For a single input residue, the attainable endpoints are a translate of the subset sums of the M−1 units. Adjoining each unit to the list grows the subset-sum set by at least one until it fills the wheel: a proper nonempty set cannot be invariant under translation by a unit. Thus the same length t works for every requested transition. Use it r times, choose η and r_t so 3^(1+η+r*r_t)<3+ε and 3^(r*r_t)<1+ε. This gives the stated inequalities with strict slack in the bare slopes. It implements a finite ordered [handoff chain](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/01-canon/theorems/THM-2310-quantitative-beta-shift-gluing-of-positive-handoffs.md) without inserting tall all-odd waits.

Any finite word specifies a unique dyadic parity cylinder; impose a_0 by CRT. The actual orbit values on this progression are the bare slopes times n plus fixed carries; consequently sufficiently large seeds retain all strict inequalities. All prefix slopes at distinct times are distinct, by unique factorization in 2 and 3; every pair of times excludes at most one seed for collision. The guarded operation here is a same-slope two-letter exchange affecting one interior height and one additive terminal mark, not a change to the entire clock. Compare [guarded computation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-computation) and the [literal table arcs](https://github.com/eliottcassidy2000/math/blob/7b29b2186de46a651cff0a9febe21abc6f7ddbd7/research/collatz-two-sided-multiplication-table-graph-and-exact-seams.md). The asymptotic factor 3 also holds in physical table orders 4x±1 since the offsets are bounded.

## Lower bound and finite veto

For 1<ρ<3, take a j with 3^r_j>ρ. Every bare slope at time j is 3^a/2^j, a∈{0,...,j}; the least one above 1 is 3^r_j and none equals 1. The finitely many possible length-j affine maps therefore cannot put x_j in [n,ρn] for all sufficiently large n: each slope has a fixed positive separation from that closed ratio interval, and its carry divided by n tends to zero. Any segment confined to this strip has length <j for all sufficiently large seeds. At each of its times there is at most one viable count a since the ratio between neighboring slopes is 3. In fact positive-time points in the strip, for sufficiently large seeds, force exactly the mechanical word through the chosen duration. Among the finitely many durations <j, their positive endpoint ratios are bounded away from 1 for sufficiently large seeds. This proves the lower bound without assuming a conjectural escape or identifying any actual infinite orbit.

A modular refinement needs no end-height tightness: choose a prime P coprime to 6, larger than j, and not dividing any 2^t−3^ceil(tα) for 0<t<j. For each allowed duration, return modulo P then imposes a single seed residue, by the corresponding affine congruence. Thus at most j−1 residues can host a late return confined to [n,ρn]. Below 3, an interior cap can really veto residue classes; above 3 it cannot, for any finite list of named checkpoints. This does not show that an orbit of interest supplies such a cap or even supplies the returns. For context, [Tao's first-passage theorem](https://doi.org/10.1017/fmp.2022.8) is a result for almost all starts and uses much stronger distributional input than these finite constructions.

## Exact replay

At modulus 7 the path of checkpoint residues 0→3→6→0 is achieved in three blocks of 569 shortcut steps on both rails. All steps stay inside the factor 31/10 band, and the final height is below 101/100 of the seed. The replay uses integer comparisons for every asserted inequality (printed peak ratios are truncated).
```js
const M=7, I=[0,3,6,0], mod=(a,b)=>(a%b+b)%b;
let P=1n,Q=1n, w=[], sites=[], t=0;
for(;t<40000;){
 Q*=2n;t++;let o=P<Q;if(o)P*=3n;
 w.push(+o);
 if(t>1 && !o && 50n*P<51n*Q)sites.push(t-1);
 if(sites.filter(i=>i<t-1).length>=M-1 && 500n*P<501n*Q) break;
}
sites=sites.filter(i=>i<t-1).slice(0,M-1);
if(t===40000||sites.length<M-1||sites.some(i=>w[i]||!w[i+1]))throw Error("sites");
function rail(s){
 function change(bits){
  const v=w.slice();sites.forEach((i,j)=>{if(bits>>j&1){v[i]=1;v[i+1]=0;}});return v;
 }
 const inv2=4;
 function image(v,x){for(const o of v)x=mod((o?3*x+s:x)*inv2,M);return x;}
 const W=[];const masks=[];
 for(let j=1;j<I.length;j++){
   let m=0;while(m<1<<sites.length && image(change(m),I[j-1])!==I[j])m++;
   if(m===1<<sites.length)throw Error("mod");masks.push(m);W.push(...change(m));
 }
 let A=1n,B=1n,C=0n;
 for(const o of W){if(o){A*=3n;C=3n*C+BigInt(s)*B;}B*=2n;}
 function inv(a,b){let x=1n,y=0n, m=b;for(;b;){const q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("inverse");return mod(x,m);}
 const c=mod(-C*inv(A,B),B);
 const x0=c+B*(mod((BigInt(I[0])-c)*inv(B%7n,7n),7n)+700n);
 let x=x0,base=x0, peak=x0,z=[x%7n];const seen=new Set([x]);
 W.forEach((o,k)=>{
  if(Number(x%2n)!==o)throw Error("parity");
  x=(o?3n*x+BigInt(s):x)/2n;
  if(x<=base||10n*x>=31n*x0||seen.has(x))throw Error("height");
  seen.add(x);if(x>peak)peak=x;
  if((k+1)%t===0){base=x;z.push(x%7n);}
 });
 if(String(z)!==String(I)||100n*x>=101n*x0)throw Error("checkpoints");
 return [s,masks, String(x0).length,Number(1000000n*peak/x0)/1e6,Number(1000000n*x/x0)/1e6];
}
console.log(t,sites,rail(1),rail(-1));
```
