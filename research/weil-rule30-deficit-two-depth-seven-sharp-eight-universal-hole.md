# Rule 30: deficit two is attained at depth seven but impossible at every depth ≥8

2026-12-22. Extends [Lagrange's depth-four/five near-full selector](https://github.com/eliottcassidy2000/math/blob/291fefa8b4805e139d2bb3cea58a579e515937b3/research/lagrange-rule30-depth-four-five-near-full-fibers-defect-pruning.md) and [Euclid's universal missing-one theorem](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md). Hadamard independently reached the depth-six word. In the exact same initialized left-wall fixed-width model:

* Depth six has 4094 actual prehistories for the first time at width 41.
* **Depth seven has 16382 prehistories for the first time at width 48.**
* **Depth eight has no word at any width with 65534 prehistories.** By composition and Euclid's missing-one theorem, 4^k−2 is absent at every k≥8.

This is an unbounded-width impossibility proof via a finite exact quotient and independently via full multiplicity exploration, not a width-limited search. It does not claim a complete spectrum at depth five or higher, or a Rule30 center-column result.

## 1. Saturation is an exact complement read

Let N=4^k. The initialized multiplicity vector v moves by deterministic state maps: each cell mass is pushed in its entirety and coalesces by addition. For target wall mass N−D, instead retain the exact complement mass D. Replace each coordinate c by min(c,D+1). Since

    min(a+b,D+1)=min(min(a,D+1)+min(b,D+1),D+1),

saturation commutes with every deterministic pushforward. It is therefore a true finite-state quotient (including all suffix behaviors for this target) and not merely a necessary inequality. Test success by the sum of the capped masses outside the all-zero wall equal to D. A saturated coordinate in that complement alone exceeds D, so equality holds iff the exact total outside is D. The original total mass N never changes.

For D=2, reject if there is neither a group of mass 2 nor at least two groups of mass 1. A future complement would be a union of current groups; without such a subset no continuation can succeed. This pruning is sound independently of saturation. Deduplicate the entire capped vector at its actual state addresses, not just its multiset of masses. Breadth-first exploration of this quotient proves shortest widths; exhausting it proves absence at every width.

## 2. Results

|depth|word, right-to-left scan order|width|capped states popped before hit|discovered states|pruned edges|
|---:|---|---:|---:|---:|---:|
|4|10000010010001000010100010011|29|486|520|260|
|5|100011111101101100010101101111011|33|7056|8592|2988|
|6|10000000100000101000000101111001000010011|41|31306|36734|12716|
|7|100000111000110110000001110100101011111001111011|48|918898|1101026|354856|
|8|no word|—|all 1035|1035|978|

Counts of popped states in the hit rows are zero-based head indexes, not total processed vertices. Exact mass (uncapped) sparse exploration at depth eight independently exhausted 1291 states, 1240 pruned edges. The depth-eight searches have no width cutoff. The primary capped search has no resource cutoff in the replay below.

Literal independent inverse recursion and BigInt forward iteration checked every predecessor of the displayed words. At depth seven the four branches have 4096,4096,4094,4096 prehistories, all 16382 distinct. Earlier branches likewise give 64,64,62,64 at depth four; 256,256,254,256 at five; 1024,1024,1022,1024 at six.

## 3. Exact propagation

For fixed width, f_k(y)=Σ_{F(x)=y}f_{k−1}(x), with at most four summands. For k≥9, attaining 4^k−2 requires four summands (fewer lose at least 4^(k−1)>2). The four deficits from their respective maximum sum to 2. Since no summand is deficient by one at any k−1≥2, exactly one summand would have deficit two. But that is absent at depth eight, so induction excludes it at every larger depth. This uses the actual common output word and the correct initialized model; no extrapolation of the first-width sequence is needed.

## 4. Replay

```js
function first(k,D=2,exact=false){
 const N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),cap=D+1;
 const sat=x=>exact?x:Math.min(cap,x);
 let initial=new Uint32Array(N);
 for(let u=0;u<N;u++){
  let pref=[],s=0;
  for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];
   for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}
  initial[s]=sat(initial[s]+1)
 }
 let T=[new Uint32Array(N),new Uint32Array(N)];
 for(let y=0;y<2;y++)for(let s=0;s<N;s++){
  let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t
 }
 // Packed state/cap keys have a variable-width representation, never truncate the high state bits.
 function key(w){if(exact)return w.join(",");if(k<=7)return String.fromCharCode(...w);let a=[];for(let c of w)a.push(c&65535,c>>>16);return String.fromCharCode(...a)}
 let init=[];for(let s=0;s<N;s++)if(initial[s]){if(exact)init.push(s,initial[s]);else init.push(s*4+initial[s])}
 let S=[Uint32Array.from(init)],I=new Set([key(init)]),parents=[[-1,-1]],pruned=0;
 let v=new Uint32Array(N);
 for(let head=0;head<S.length;head++){let a=S[head];for(let y=0;y<2;y++){
  let touched=[];
  const put=(s,c)=>{let t=T[y][s];if(!v[t])touched.push(t);v[t]=sat(v[t]+c)};
  if(exact){for(let j=0;j<a.length;j+=2)put(a[j],a[j+1])}else for(let c of a)put(c>>2,c&3);
  let outside=0,ones=0,twos=0;
  for(let t of touched){if(t!==0)outside+=v[t];if(v[t]===1)ones++;if(v[t]===2)twos++}
  if(outside===D){let bits=[y],h=head;while(parents[h][0]>=0){bits.push(parents[h][1]);h=parents[h][0]}
   return {word:bits.reverse().join(""),head,retained:S.length,pruned}}
  if(!twos&&ones<2){pruned++;for(let t of touched)v[t]=0;continue}
  touched.sort((a,b)=>a-b);let w=[];
  for(let t of touched){if(exact)w.push(t,v[t]);else w.push(t*4+v[t]);v[t]=0}
  let s=key(w);if(!I.has(s)){I.add(s);S.push(Uint32Array.from(w));parents.push([head,y])}
 }}
 return {word:null,retained:S.length,pruned}
}
const a=first(7),b=first(8),c=first(8,2,true);
if(a.word!=="100000111000110110000001110100101011111001111011"||a.head!==918898||a.retained!==1101026||a.pruned!==354856)throw Error("depth seven");
if(b.word!==null||b.retained!==1035||b.pruned!==978)throw Error("cap closure");
if(c.word!==null||c.retained!==1291||c.pruned!==1240)throw Error("exact closure");
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""))}return out}
const w=a.word,k=7;let B=pre(w).map(s=>[s]);for(let j=1;j<k;j++)B=B.map(x=>x.flatMap(pre));
if(B.map(x=>x.length).join()!=="4096,4096,4094,4096")throw Error("branch counts");
let all=B.flat(),m=(1n<<BigInt(w.length))-1n;if(new Set(all).size!==16382)throw Error("distinct");
for(let x of all){let z=BigInt("0b"+x);for(let j=0;j<k;j++)z=((z<<2n)^(z|(z<<1n)))&m;if(z!==BigInt("0b"+w))throw Error("forward");}
```

Independent exact-mass verification used a sparse Map of full positive counts and ordinary decimal keys, rather than the saturated packing; same exhausted size stated above. The use of Uint32Array in the combined replay is important at depth eight, where 4^8 does not fit Uint16.

## Three fresh archive transfers

* [November S261 saturating nonnegative Chan–Pak semiring](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/session261_creative_chanpak_20261111/wildcard/CONNECTIONS.md) turns an exact target into an all-depth finite-language rejection. Here the cap is on the complement rather than the target, making the state reduction enormous at near-full mass.
* [S197 two-port continuation](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/session197/two-port/PROOF.md) retains the positive counts at literal physical interface signatures, and only then caps them. Here distinct stack state addresses stay marked, since the same multiplicity histogram can have different successors.
* [October Zeckendorf guard automaton](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/zeckendorf_guard_automaton_20261003.md) separates arithmetic reachability from a coarse finite color register. We must preserve the exact saturated multiplicities on actual initialized states, rather than reduce mod 2 or extrapolate a run shape.

This proves a new permanent near-full hole at fixed-wall depth, and not the periodicity, complexity or asymptotic density of Rule30's central column.
