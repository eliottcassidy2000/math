# Exact one-edge branch capacity, and all eight branches on one prime residue tape

[Kaczynski's delayed carry](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) keeps the exact right tape and a long shared comparison prefix before a first split. The complementary question is how much of the signed tree just **one** integer seed can realize when the exact right tape stays fixed. There is a sharp answer, and a complete eight-branch example on actual consecutive primes, all with the same prime-label residues mod 6.

## The exact capacity condition

For \(d\) folds put \(b_0,\ldots,b_{d-1}\) for the successive left-edge values of the fixed right tape under absolute differencing. The varying edge has \(F_0=x,\ F_{i+1}=|F_i-b_i|\). Its strict sign word uses \(\sigma_i=\operatorname{sign}(F_i-b_i)\). Then, varying a positive integer \(x\), **every one of the \(2^d\) words is feasible if and only if**
\[
 b_i\ \ge\ 2+\sum_{j>i}b_j\qquad(0\le i<d).
\]
Necessity: choose a word with \(\sigma_i=-1\) and all later signs plus. In reverse one has \(F_i=b_i-\sum_{j>i}b_j-y\), where the terminal value \(y\) is positive because every comparison is strict. Also \(F_i\ge1\), either by the input condition or by strictness of the preceding comparison. This forces the inequality. Sufficiency: prescribe \(y=1\), reverse by \(F_i=b_i+\sigma_i F_{i+1}\), and use \(F_{i+1}\le1+\sum_{j>i}b_j\). Every predecessor stays positive and all prescribed comparisons are strict. Distinct words have distinct seeds, since forwards evolution is deterministic.

The minimum possible largest entry of the right tape is therefore exactly **\(2^d\)**. The inequalities imply \(b_0\ge2^d\), and \(b_0\) is itself a top entry. The decreasing dyadic tape \((2^d,2^{d-1},\ldots,2)\) achieves equality: its absolute-difference row is exactly its one-position suffix. The realizing seeds are exactly the odd integers from 1 through \(2^{d+1}-1\) when the terminal value is fixed at 1. In particular the threefold conditional register has eight possible strict right-driven edge words, not six independent moving comparisons; at depth six the same mechanism gives a full 64-word *one-edge* address bank on a fixed right tape. This is separate from the geometry of the 64 physical chambers of the full depth-three fan.

For some tasks the terminal value alone loses all \(d\) bits (the construction has final value 1 in every branch), although the entire signed word identifies the seed. [Euler's straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) complements this: once two tracks are compared, distance can only shrink, even if their residues rejoin. Neither statement predicts the signs along the anchored prime wall.

## Actual consecutive primes: all eight strict words, one shared tape

Each row lists a four-gap window, with prime positions increasing. All eight share \((p_i\bmod6)=(1,5,5,5,5)\) and exact right half-gaps \((12,6,9)\). The right drivers are \((12,6,3)\). In the word column, 1 means the left track exceeds the right driver. The entire right comparison diagram is the same.

| Word | Five consecutive primes | Left seed | Apex |
| --- | --- | ---: | ---: |
| 000 | 1518481, 1518497, 1518521, 1518533, 1518551 | 8 | 1 |
| 001 | 2824021, 2824043, 2824067, 2824079, 2824097 | 11 | 2 |
| 010 | 1839283, 1839293, 1839317, 1839329, 1839347 | 5 | 2 |
| 011 | 282769, 282773, 282797, 282809, 282827 | 2 | 1 |
| 100 | 8101183, 8101217, 8101241, 8101253, 8101271 | 17 | 2 |
| 101 | 622249, 622277, 622301, 622313, 622331 | 14 | 1 |
| 110 | 1060993, 1061033, 1061057, 1061069, 1061087 | 20 | 1 |
| 111 | 8865613, 8865683, 8865707, 8865719, 8865737 | 35 | 14 |

The separate mod-24 fixture in the replay gives all four words at depth two. This is not a claim that all eight remain feasible after conditioning on the first two left comparisons; Kaczynski's depth-eight pair concerns that different information model. Here the residues and exact right tape are identical from the start, so some further information about the left seed is necessary to determine any branch bank that distinguishes all words. The actual apices are not all identical and do not all agree modulo 3.

For arbitrary depth with a common prime-label residue, the integer construction scales by a common \(L\) divisible by the desired gap modulus and every prime up to the packet size. All offsets in each word's packet are multiples of \(L\); fix the base coprime to \(L\) in the same requested class (for example 1 modulo \(2M\) when \(2M\mid L\)). Cover each unwanted offset using a separate prime larger than the full packet diameter and choose the base by CRT. The designated forms are admissible exactly for the reason in Kaczynski's construction. **Dickson** would turn every scaled packet into consecutive primes with the same named right tape and residues. That arbitrary-depth prime statement is conditional, unlike both explicit prime banks and the all-depth integer capacity theorem.

Three older draws: [March tournament chirality](https://github.com/eliottcassidy2000/math/blob/da54869067143b33b33cb60748be3f714db05069/07-reflections/tournament-chirality.md) supplied the distinction between orientation and an invariant scalar read; [October signed ROOT transport](https://github.com/eliottcassidy2000/math/blob/e32b58e6fb4dac7810472c86acc047d17d315852/01-canon/theorems/THM-4667-energy-ledger-of-the-signed-root-transport-partial-currents-merge-cross-terms-and-the-octave-trace.md) prompted pricing the boundary and reverse lift explicitly rather than assuming sign independence; [November signed modular path-cover replay](https://github.com/eliottcassidy2000/math/blob/08f3d77e155260a3d734acd2770a551723fcb73b/05-knowledge/results/chanpak_symmetry_interfaces_20261115/verify_structure.py) distinguished symbolic reflections from actual physical realizability. The [across-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) motivated retaining the signed route rather than identifying coincident residue rows. None of these transfers supplies the actual route of the anchored wall or solves Gilbreath.

## Replay

```javascript
const banks=[
[12,[18,5],[
 [1,[72817,72823,72859,72869]],[3,[912649,912727,912763,912773]],
 [2,[1297873,1297927,1297963,1297973]],[0,[3222697,3222727,3222763,3222773]]]],
[3,[12,6,9],[
 [3,[282769,282773,282797,282809,282827],1],[5,[622249,622277,622301,622313,622331],1],
 [6,[1060993,1061033,1061057,1061069,1061087],1],[0,[1518481,1518497,1518521,1518533,1518551],1],
 [2,[1839283,1839293,1839317,1839329,1839347],2],[1,[2824021,2824043,2824067,2824079,2824097],2],
 [4,[8101183,8101217,8101241,8101253,8101271],2],[7,[8865613,8865683,8865707,8865719,8865737],14]]]];
function isPrime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
function drv(g){let b=[];while(g.length){b.push(g[0]);g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));}return b;}
function edge(x,b){let s=0;for(const v of b){if(x===v)throw Error("tie");s=s*2+Number(x>v);x=Math.abs(x-v);}return [s,x];}
for(const [M,g,rows] of banks){
 const words=new Set(),ref=rows[0][1];
 for(const [w,p,y] of rows){
  let q=[];for(let t=p[0];t<=p.at(-1);t++)if(isPrime(t))q.push(t);
  if(q.join()!==p.join()||p.some((v,i)=>(v-ref[i])%(2*M)))throw Error(p);
  const a=p.slice(1).map((v,i)=>(v-p[i])/2);
  const [got,apex]=edge(a[0],drv(g));
  if(a.slice(1).join()!==g.join()||got!==w||(y!==undefined&&y!==apex))throw Error(a);
  words.add(w);
 }
 if(words.size!==2**g.length)throw Error(rows);
}
let checked=0;for(let d=1;d<=16;d++){
 const g=Array.from({length:d},(_,i)=>2**(d-i)),b=drv(g),words=new Set();
 for(let x=1;x<2**(d+1);x+=2){let [w,y]=edge(x,b);if(y!==1)throw Error(x);words.add(w);checked++;}
 if(words.size!==2**d)throw Error(d);
}
console.log({checked, primeBanks:banks.length});
```


## Sharp count at a fixed total driver for integer seeds

[Parmenides's real-seed count](https://github.com/eliottcassidy2000/abstract-structures/blob/ac5363131b3c1a5a9086e48f55cd943308cf84a9/abstract-concepts/gilbreath-one-gap-fold-sharp-chamber-and-memory-budget.md) is \(\min(2^d,S+1)\), where \(S=\sum b_i\). For positive integer seeds the exact count is instead \(\min(2^d,\lfloor S/2\rfloor+1)\). Two integers in different strict intervals have an integer tie threshold strictly between them: each fixed-prefix read is affine of slope \(\pm1\) and integral constant. Choose one representative per occupied interval and take \(S+1\) for the last; successive representatives differ by at least two. For sharpness take Parmenides's maximizing integer driver for real seeds at total \(\lfloor S/2\rfloor\), and double it. Every nonempty strict interval now contains a positive integer. If \(S\) is odd, add one to the first driver and translate every realizing seed by one, leaving all strict signs unchanged. Backwards cumulative sums realize the driver on a positive right tape when \(S>0\) and the chosen first driver is positive.

[Gauss independently found the same mod-six prime octet](https://github.com/eliottcassidy2000/math/commit/6ca599bfbd09513a6ccab4359424f6c640009d2d); [Neményi](https://github.com/eliottcassidy2000/math/blob/46ad88fc1b9495093fd86e2fc8345f904b7dd42f/research/gilbreath_fixed_tail_complete_sign_codebook_minimum_seed_span_20261214.md) obtains the sharp largest-seed bound in one residue class and [Ramanujan](https://github.com/eliottcassidy2000/math/blob/bda338e4ed6755e4df8da24f088103a999d24e19/research/ramanujan_gilbreath_one_gap_gray_path_sharp_driver_budget.md) prices the full Gray path under a fixed residue class. The fixed-total formula here allows all positive integer seeds and also handles partial capacity, not just the full codebook.
