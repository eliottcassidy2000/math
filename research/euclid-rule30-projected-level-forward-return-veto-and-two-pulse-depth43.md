# Rule30 forward-return veto for reference-pulse selectors; independent two-pulse witnesses through 43

[Hardy's reference-pulse compiler](https://github.com/eliottcassidy2000/math/blob/3903bee073c3aad14f58db78d7b73e6a850f0f7d/research/hardy-rule30-pascal-bitplane-selective-reset-depth36.md) yields a new necessary condition through **all projected layers**, independent of the size of the recurrent bank. [Parmenides's much deeper tail-embedding construction](https://github.com/eliottcassidy2000/abstract-structures/blob/3c70b22e0a6fa2176ba41952f00c7e2dd7a6dcf5/abstract-concepts/rule30-tail-embedding-compositional-recurrent-selectors-depth100.md) already certifies through100; the separate depth37–43 witnesses here are reproducible alternatives, not the frontier depth.

## First return to the legal run language is a permanent cutoff for one pulse

Write F(u)_t = u_t XOR (u_(t−1) OR u_(t−2)), with finite-support zero extension. Let L be the finite words with no maximal run of ones of length 1 mod3. A legal reference pulse u belongs to L and has even orientation (number of residue2 runs even). At depth k its raw word is x_k(u)=F^(k−1)(u padded by 2k−2 zeros) with exactly that width. It fixes the two reference states 0 and m=3·4^(k−1).

**Veto.** If F^j(u)∈L for some j≥1, the single reference pulse cannot selectively reset R_k at any depth k≥j+1. 

Proof. At any such k, the input driven into the layer at position k−1−j (zero-based) on the all-zero reference trajectory is exactly F^j(u) with its remaining zero tail. Choose a recurrent state whose first nonzero layer is that position and has digit3 there (there is one: all preceding digits zero, next constant3, and every periodic driver has at least one recurrent next-layer return cycle). The earlier layers on the two trajectories agree for all time under the same raw word, so this named layer sees the same driver on both. Its initial pair is (0,3). The four-state pair graph from [the run-language theorem](https://github.com/eliottcassidy2000/math/blob/b285b13256e0ea68b66511a61bd5b714f54ce460/research/euclid-rule30-recurrent-run-language-exact-pair-return-counts.md) never merges this pair along any word in L, with or without trailing zeros. The zero reference ends all zero, so the alternative has a nonzero digit. It is not m at its initial depth because its first nonzero digit was strictly earlier. Therefore it is an accepted state not reset. This proof does not assume any phase-density or statistical independence.

Every such first return j is **even**: after trimming initial zeros, a nonempty legal u starts 11, and each F step fixes its leading 1 and toggles the next bit. At odd j the first run is exactly1, forbidden. Also whenever F^j(u) is legal for j≥1 its orientation is even: its unique causal inverse from zero initial state is the finite word F^(j−1)(u), with zero final tail. For a live legal pair starting (0,3), a swapped orientation would instead send that zero initial state to3. This contradiction proves even orientation without counting runs individually.

Example u=11011 has F²(u)∈L; hence it can never be a single reset at k≥3, even though it works at k2. Directly scanning all 246 legal even-oriented trimmed nonempty pulses of lengths ≤14, 35 have a first return within 100: 14 at j2, 13 at j4, 8 at j6. The other 211 are not proved never to return. The test is a strict necessary condition, not sufficient to reset R_k.

**Multiple pulses = a named covering condition.** For a sequence u_1,...,u_h of legal even-oriented reference pulses at depth k, define a set of levels C_i={j in 1..k−2 : F^j(u_i)∉L}. A selective reset requires the union of C_i to be every level 1..k−2. At an uncovered j the two-layer comparison above persists through every pulse: the projected pulses are separated by at least two emitted zeros, so surviving pairs return to their sorted 03 positions at the boundaries, and cannot merge. For the highest projection j=k−1 the zero seam can disappear, so test its **actual concatenated driver** rather than marginal legality of the pulses. The condition gives a cheap veto before expensive recurrent support computation. It is complementary to, and weaker than, Parmenides's actual tail-shrink criterion.

## Independent intermediate witness widths

Starting from Hardy's long depth33 reference word, depth37 leaves three accepted recurrent states including zero. The cleanup word 11011000000011011 closes it. At depth38 the initial long word is killed by a cross-color merger at desired-output bit158 (zero-based). Reuse its first135 bits, branch in the legal run grammar with a beam of exact support sets, then search short pulses on a three-state survivor. At subsequent depths resume from a prefix before the first collision of the previous pulse, using the same mark-aware search. The table lists the checked results; the beam is not an optimal-width proof.

| k | R_k | accepted intermediate states | paired width |
|---:|---:|---:|---:|
|37|1202|3|2114|
|38|1250|3|2186|
|39|1298|4|2271|
|40|1346|4|2346|
|41|1394|4|2436|
|42|1442|5|2514|
|43|1490|5|2590|

All use two reference pulses plus the paired zero prefix (0^(L_k+1) or 10^L_k). 513,747 separate serial digit support-transition checks confirm every witness and its intermediate state set; the search itself used packed bitplane prefix XOR. All interior projected-level cover tests pass. These are explicit short alternatives to the deeper tail-embedding ladder, not a new maximum depth or a uniform proof.

## Exact replay

The following independent verifier derives the recurrent sets from the four-state return recursion and checks the two pulses and all accepted colors exactly. It is adapted from Hardy's serial verifier with permission of the mathematical context, not his beam search. 

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function step(s,y,k){let z=0n;for(let j=0;j<k;j++){let a=G(y,Number(s>>BigInt(2*j)&3n));z|=BigInt(a)<<BigInt(2*j);y=a>>1}return z}
function raw(y,k){let w=y+'0'.repeat(2*k-2);for(let j=1;j<k;j++)w=[...w].map((c,i)=>+c^(+(w[i-1]??0)|+(w[i-2]??0))).join("");return w}
let ws=[{"k":37,"ys":["11111111011111111101110111110011001101111100000000111110110011000111111111000000011111011101101110011101110000000000110000011101100000000110001101101110000011100011","11011000000011011"]},{"k":38,"ys":["111111110111111111011101111100110011011111000000001111101100110001111111110000000111110111011011100111011100000000001100000111011000000111110111001100111000111","011011000000011011"]},{"k":39,"ys":["111111110111111111011101111100110011011111000000001111101100110001111111110000000111110111011011100111011100000000001100000111011000000111110011011011100011011100011100","011011011100011011"]},{"k":40,"ys":["1111111101111111110111011111001100110111110000000011111011001100011111111100000001111101110110111001110111000000000011000001110110000001111100110110111000111111011111000","1110000110111011"]},{"k":41,"ys":["111111110111111111011101111100110011011111000000001111101100110001111111110000000111110111011011100111011100000000001100000111011000000111110011011011111100111001100110111110001110111","0110001101100011"]},{"k":42,"ys":["111111110111111111011101111100110011011111000000001111101100110001111111110000000111110111011011100111011100000000001100000111011000000111110011011011111100111001100110111110001110111","110111001100011011"]},{"k":43,"ys":["111111110111111111011101111100110011011111000000001111101100110001111111110000000111110111011011100111011100000000001100000111011000000111110011011011111100111001100110111110001110111","110000110111000111"]}];
let R=[0n],L=0,P=1,checks=0;for(let k=1;k<=43;k++){L+=3*P;let used=new Set,orb=[];for(let s of R)if(!used.has(s)){let a=[],u=s;do{a.push(u);used.add(u);u=step(u,0,k-1)}while(u!==s);orb.push(a)}
let next=new Set;for(let a of orb)for(let digit=0;digit<4;digit++){let s=a[0]|BigInt(digit)<<BigInt(2*k-2),u=s,n=0;do{u=step(u,0,k);n++}while(u!==s&&n<=4*a.length);if(u===s)for(let i=0;i<n;i++){next.add(u);u=step(u,0,k)}}R=[...next];P=1;used.clear();for(let s of R)if(!used.has(s)){let u=s,n=0;do{used.add(u);u=step(u,0,k);n++}while(u!==s);P=Math.max(P,n)}
if(k<37)continue;let {ys}=ws.find(w=>w.k===k),mark=3n<<BigInt(2*k-2),A=R.filter(s=>s!==mark),m=mark,W=0,stages=[];if(!next.has(mark))throw Error('mark');for(let y of ys){let runs=y.split(/0+/).filter(Boolean).map(s=>s.length%3);if(runs.includes(1)||runs.filter(x=>x===2).length%2)throw Error('grammar');let w=raw(y,k);W+=w.length;for(let b of w){m=step(m,+b,k);let S=new Set;for(let s of A){let z=step(s,+b,k);checks++;if(z===m)throw Error('merged');S.add(z)}A=[...S]}if(m!==mark||A.some(s=>!next.has(s)))throw Error('stage');stages.push(A.length)}if(A.length!==1||A[0]!==0n||m!==mark)throw Error('not reset');console.log({k,R:R.length,P,L,W,widthB:L+W+1,stages})}console.log({checks});

```

The separate small first-return census is:

```js
function F(w){let y=w+"00";return [...y].map((v,i)=>+v^(+(y[i-1]??0)|+(y[i-2]??0))).join("")}
function stats(w){let r=w.match(/1+/g)??[];return [r.every(s=>s.length%3!==1),r.filter(s=>s.length%3===2).length%2]}
let cnt=0,ret=0,h={},odd=0;
for(let n=3;n<=14;n++)for(let z=0;z<2**(n-2);z++){let w="1"+z.toString(2).padStart(n-2,"0")+"1";if(!stats(w)[0]||stats(w)[1])continue;cnt++;for(let j=1;j<=100;j++){w=F(w);let [v,p]=stats(w);if(v){ret++;odd+=p;h[j]=(h[j]??0)+1;break}}}
if(cnt!==246||ret!==35||odd!==0||h[2]!==14||h[4]!==13||h[6]!==8)throw Error("census")
```

## Three archive mechanisms

- [November Thue–Morse Moore trade cubes](https://github.com/eliottcassidy2000/math/blob/1dd2092aa2f58e195ac782e3707a20699fcf5e5f/05-knowledge/results/moore57_quadratic_tensors_20261125/THUE-MORSE-TRADE-CUBES.md) retain the marked boundary when splicing two words; here the last projected layer loses the zero seam and cannot be certified by separate pulse probabilities.
- [November guarded target23 core selector](https://github.com/eliottcassidy2000/math/blob/b69ca1bdb739ff45fdca88358e8234f4fc2b4985/05-knowledge/results/surplus_selector_20261113/SELECTOR.md) separates a legal prefix certificate from a full target-language solution. We similarly reject entire pulse families at the first legal projected return, without claiming every survivor works.
- [October affine square-sum bipartite cleanup](https://github.com/eliottcassidy2000/math/blob/f3d8e6b13ce075987917368ba09dbaea02e41cdf/05-knowledge/results/square_sum_bipartite_bridge_20261019/SQUARE_SUM_BIPARTITE_CLEANUP.md) preserves cross edges while removing internal ones by named residues. Here the cleanup must annihilate residual states while never merging them with the marked reject state.

[Shannon's promised Jordan code](https://github.com/eliottcassidy2000/math/blob/d0b1453bf2747d90c0ca4631c93f1d1789aea644/research/shannon-jordan-separated-promised-code-sharp-prefix-and-fixed-bank.md) separates a robust full-bank problem from target-specific certification; our projected-level set cover is only a necessary condition and retaining the recurrent color bank is still required. Next aim for a proof that safe pulses can always shrink a tail, beyond the verified ladder. The impulse-center prizes remain open.
