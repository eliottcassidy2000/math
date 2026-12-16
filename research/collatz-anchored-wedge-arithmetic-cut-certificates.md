# Collatz receipts on a tournament wedge: arithmetic anchors and a sparse comparison graph

A larger tournament can store more of a Collatz path; that is not a proof of descent. This note separates the exact integer link, the modular arithmetic used to read it, and the redundant graph needed if comparison reports can be wrong.

Sources: [fixed-count order-n receipts](https://github.com/eliottcassidy2000/math/blob/188128775dca1c7e3ca33f3c23a407429099a98e/05-knowledge/results/collatz_triangle_receipt_tapes_20261209/README.md), [growing tournament wedge](../05-knowledge/results/simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md), [joint viewpoint receipts](../05-knowledge/results/collatz_joint_viewpoint_tournament_receipts_20261209.md), [the one-eighth table and its missing intercept](../05-knowledge/results/ramanujan_collatz_eighth_wedge_20261130/README.md), and [Neményi's physical cut budgets](https://github.com/eliottcassidy2000/math/blob/25d426f99f22e3451ff5675dfc35d10dc71e8b82/research/physical-edge-one-lie-petersen-and-platonic-cut-budgets.md). The new graph theorem is the exact alphabet-independence of zero-versus-nonzero cut detection for every lie budget, applied to marked integer residues.

## 1. Fix the integer before comparing any views

Use the shortcut Collatz map T. For a specified binary word of length t let its formal affine endpoint be (An+B)/D. Here D=2^t, A=3^o and the carry B is formed by ordered composition, not from the counts. A word is legal for n **iff** D divides An+B. Indeed the terminal numerator is congruent modulo every prefix denominator to the prefix numerator times the odd suffix multiplier. Thus terminal integrality enforces all prefix integralities simultaneously. At each single step its map is integral exactly at the required parity. This is a separate exact guard; an odd multiplication table does not choose the guard.

Choose a list of prefixes and a proposed integer endpoint y_i at each. Define the true-but-not-explicitly-propagated endpoint v_i by its affine expression and the defect e_i=v_i−y_i. Include an anchor at time zero with y_0=n, so e_0=0. Use any verified H with 1≤v_i,y_i≤H for all probes. For example, given t, H=(n+1)3^t is a crude known bound and y_i can be range-checked. Pick odd M>H, or combine odd moduli with lcm >H. The modular odd-table wedge computes

    e_i ≡ (A_i D_i^(−1)) n + B_i D_i^(−1) − y_i   (mod M).

Use the signed-transpose wedge for the products, and keep the additive carry and rooted dyadic guard as named extra registers. Thus all e_i are zero as integers iff their residue marks all equal that of anchor 0. Together with the **integer** comparison 0<y_last<n, this certifies a decrease of this same n. The analogous lateral certificate is two legal runs meeting exactly, one beginning at a proven smaller integer; it needs a bound for both runs and the same anchored equality checks. For a least-counterexample argument the smaller integer can be taken as already discharged; for a standalone certificate it needs its own verified chain.

**No fixed odd wheel can replace the height guard.** For any fixed lcm M, take large k, n=2Mk−3, use the legal one-odd-step word, and claim the endpoint n−1. In reality T(n)=3Mk−4, strictly *above* n, but its difference from the claimed endpoint is Mk. The fake descent passes every residue check on that wheel, even if the marked starting n is exact. Any graph of those comparisons, triangle, pentagon or complete, sees precisely the same residue data. This isolates the required scale-dependent mark.

## 2. The exact graph theorem: arbitrary residues cost no more than bits

Choose an undirected comparison host on the named chart vertices (a sparse subset of available tournament comparisons). A read returns just [e_u≠e_v] modulo M. Reads may be adaptive, each physical edge at most once, with at most s wrong bits across the whole run. We ask simply whether all vertex labels agree, not to recover any labels.

**The optimal zero/nonzero budget is exactly the same for any alphabet of size ≥2 as for binary labels, for any host and any s.** The statement also holds with an anchor fixed to zero, or with erasures that are flagged and in a separately fixed budget.

Proof. Fix an observed partial transcript on any adaptive branch. Drop erased reports, if any. Let p denote its number of positive bits. If p>s, a constant labeling is impossible. Otherwise the constant labeling is compatible with the report sequence. Suppose a nonconstant labeling with m distinct values is also compatible, with distance d≤s from its true equality transcript. For each value a in use, replace the labeling by its singleton indicator (label equals a). Complement the indicated binary labels when necessary to keep the anchor fixed. An original unequal edge is unequal in exactly two of the m singleton cuts, and an equal edge is never unequal. Consequently if d_a is the discrepancy on the same reported queries for singleton a,

    Σ_a d_a = (m−2)p + 2d.

Since m≥2, p≤s and d≤s, some nonempty proper singleton class gives d_a≤s. Thus there is binary ambiguity at every accepting transcript with multicolor ambiguity. Conversely every binary ambiguity is realizable using two alphabet values. An adaptive algorithm observes only the transcript, so the same decision trees are sound and complete independently of alphabet. The proof includes fixed banks and any predetermined prohibited rereads. It does not recover labels, verify all internal arithmetic operations in a single corrupted computation, or cover separate per-rail lie budgets.

**Triangle versus pentagon.** A physical C3 or C5 cannot tolerate even one lie. Both have a size-two cut, which gives a transcript simultaneously one error from zero and one error from that nonzero cut. More vertices around the same cycle do not help. In contrast the degree-three Petersen host has 3-edge-connectivity and the cited exact budgets 15 fixed and 12 adaptive, now also valid for the large modular label alphabet. K4 costs six either way. It is the fresh third edges that protect the integer receipt. This is different from testing path-independence of affine edge transports: the two tasks can both use pentagons, but only the anchored, bounded one proves that a reported endpoint equals an actual integer iterate.

## 3. Three proof-carrying layouts

* **Order-n pointer.** Keep the older Hamilton-count-three unmarked pointer tape for a recomputed certificate. Add independent physical checks of the recomputed marked packet endpoints; do not interpret the Hamilton total as evidence of descent.
* **Order-n addressed receipt.** Freeze a chronological path and use its binom(n−1,2) free orientations as the storage wedge. Write the word, lengths and selected endpoint addresses. The arithmetic table may grow independently of n; there is no requirement that its modulus equal the coordinate carrier's 2n−3. A named comparison scaffold is then used only to protect reports, not to stand in for the word. For n=27, t=59 and y=23. The 325 free chords hold the 59 parity bits and nine 13-bit checkpoint labels at deterministic times floor(it/9), i=1,…,9, with room for framing. The ten including the exact root support the Petersen test. This is a concrete finite receipt, not a uniform size guarantee for every n.
* **Reverse-routed receipt.** Search for an incoming genuine Collatz segment from a smaller seed to the marked n, rather than needing an outgoing first drop. E.g. 27→41→62→31 gives a three-shortcut lateral receipt for 31 from 27; 31's first direct decline takes 56 shortcuts. More generally all n≡4 mod 9 admit the word 110 from m=(8n−5)/9<n, since m≡3 mod 8 and (9m+5)/8=n. Similarly n≡2 mod 3 comes in one shortcut from (2n−1)/3<n. Even seeds already descend directly; the two reverse classes are disjoint, giving finite proof routes on **13/18** of positive integers from these elementary families alone (each reverse class contributes half its density among the odd integers). More general certificates can join at a common future value. A chain of checked links strictly lowers the *named seed size* even when an actual forward segment ascends or initially has length zero.

These layouts give exact checked links and identify the remaining existence problem. They do not show either that every odd seed has such a link or that its available order-n board can store a prescribed long transcript. The distinction between slope crossing and literal stopping time is the one in [Rozier–Terracol](https://arxiv.org/abs/2502.00948).

## Exact replays

The first replay uses the cited Petersen plan on all 3^9 three-color assignments with an anchored vertex, under every possible position of one flipped report (and no flip). Then it checks the singleton discrepancy identity on all K4 transcripts with three labels. The second prints the order-27 receipt. These are exact finite checks of the statement's models, not global Collatz evidence.

```js

const assert=(b)=>{if(!b)throw Error("certificate")};
const P=[[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],[7,9],[3,4],[3,8],[8,5],[4,0],[4,9],[9,6]];
const plan=[[0,6142],[1,7164],[2,14840],[3,2032],[4,18272],[5,20288],[6,6016],[9,29696],[8,24704],[13,20480],[10,2048]];
let replays=0;
for(let x=0;x<3**9;x++){
 let v=[0],y=x;for(let i=1;i<10;i++){v.push(y%3);y=(y-y%3)/3;}
 const f=P.map(([a,b])=>Number(v[a]!==v[b]));
 for(let bad=-1;bad<12;bad++){
  let used=0,found=false,seen=0;
  const read=i=>{assert((seen>>i&1)===0);seen|=1<<i;return f[i]^Number(used++===bad);};
  for(let [e,S] of plan)if(read(e)){found=P.some((_,j)=>(S>>j&1)&&read(j));break;}
  assert(found===Boolean(x)&&used<=12);replays++;
 }
}
let identities=0;const K=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
for(let n=0;n<81;n++){
 const v=Array.from({length:4},(_,i)=>Math.floor(n/3**i)%3),U=[...new Set(v)];
 if(U.length<2)continue;
 for(let bits=0;bits<64;bits++){
  const a=K.map((_,i)=>bits>>i&1),p=a.reduce((s,z)=>s+z,0);
  const d=K.reduce((s,[i,j],h)=>s+(Number(v[i]!==v[j])^a[h]),0);
  const dsum=U.reduce((z,c)=>z+K.reduce((s,[i,j],h)=>s+(Number((v[i]===c)!==(v[j]===c))^a[h]),0),0);
  assert(dsum===(U.length-2)*p+2*d);
  identities++;
 }
}
console.log({replays,identities});

function receipt(n){
 let x=n,word=[],peak=n,at=[n];do{const p=x%2;word.push(p);x=(p?3*x+1:x)/2;at.push(x);peak=Math.max(peak,x);}while(x>=n);
 const t=word.length;let A=1n,B=0n,D=1n;
 for(const p of word){A*=p?3n:1n;B=(p?3n:1n)*B+BigInt(p)*D;D*=2n;}
 if((A*BigInt(n)+B)%D||Number((A*BigInt(n)+B)/D)!==x)throw Error("gate");
 return {n,t,peak,end:x,chords:(n-1)*(n-2)/2,nineSamples:Array.from({length:9},(_,j)=>at[Math.floor(t*(j+1)/9)])};
}
console.log(receipt(27));
```
