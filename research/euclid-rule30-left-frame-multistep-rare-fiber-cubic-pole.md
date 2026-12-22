# Rule 30 left-frame multistep fibers: all-depth rate, sharp polynomial prefactors at depths 2 and 3

Start with [one-step exact wall spectrum](https://github.com/eliottcassidy2000/math/blob/27ee68760921c110a439e76513b504d5fcbfd5bf/research/euclid-rule30-left-frame-exact-one-step-fiber-spectrum.md) and [Ramanujan's four-state reset renewal](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_rule30_raw_growing_depth_reset_renewal_20261211.md). Here the map is the literal fixed-width, zero-left-padding map F_w(x)_j=x_(j−2) XOR (x_(j−1) OR x_j), iterated k times with that same wall at every step, not the free reader-background model. Let B_k(w) count desired width-w words with strictly between zero and 4^k prehistories of depth k. Put lambda>1 for the positive root of lambda^3−lambda^2−2=0 and E(z)=1−z−2z^3.

**Theorem.** For every fixed k≥1, the reachable-image fraction tends to 4^(−k), almost every reachable output has all 4^k prehistories, and
[
c_k\lambda^w\le B_k(w)\le C_k (1+w)^{k-1}\lambda^w.
]
In particular lim B_k(w)^(1/w)=lambda. At k=2 and k=3 the upper polynomial power is sharp: B_2(w)=Theta(w lambda^w), B_3(w)=Theta(w² lambda^w). The exact generating-series denominators have respectively a double and a triple E factor which do not cancel. This is a fixed-depth frame theorem; it says nothing about the single-seed center-column prizes or uniform estimates when k grows with w.

## Cascade and boundary

Reverse-scan the desired word from right to left. At each of k inverse levels guess the two terminal input bits. State s=2a+b transforms on incoming bit y to G_y(s)=2(y XOR [s≠0])+a, emitting the high bit of that new state to the next level. All 4^k actual terminal guesses are independent, but their effective cascade states are NOT uniform. Each layer emits its guessed two rightmost bits *before* the recovered stream to initialize the following layer. Specifically, starting with empty prefix, for each successive terminal guess s read the preceding prefix through G, and prepend the old s's low bit then high bit to the emitted prefix. The resulting register state is the effective initial state at that level; the emitted prefix initializes the following one. Accumulate multiplicities of equal effective initial states. After w top bits, layer j (zero-based) has processed w+2j bits; the extra bits at the end are padding zeros when all previous layers have passed their wall checks. G_0 has zero as its only zero preimage, so a final all-zero stack is equivalent to the correctly staggered wall checks. This also covers widths 0 and1, because the fictitious guesses are forced to padding zero. Every accepted actual terminal tuple gives one distinct prehistory, and vice versa. Independent direct forward iteration through width10 checks every fiber for depths1–3. The uninitialized cascade from the first draft represented a different free-register model; this correction is necessary for the actual fixed wall.

The cascade is triangular in its levels; whenever earlier levels have coalesced, the next common driving stream is fair given past bits, because every emitted bit is the incoming bit XOR a function of the previous register. Ramanujan's renewal bound gives a sequential synchronization time stochastically at most the sum of k iid full-state reset waiting times. Their generating function has dominant rate lambda/2 (the denominator E in the fair-word variable). For fixed k their convolution tail is O_k((1+w)^(k−1)(lambda/2)^w), by summing over compositions of the waiting times. A partial fiber is impossible on a fully synchronized word. Multiplying by 2^w gives the upper bound on B_k. Since exactly 2^w prehistories in total are distributed across the 2^w outputs and every nonpartial fiber is either zero or 4^k, the proportion of full fibers is 4^(−k)+O_k((1+w)^(k−1)(lambda/2)^w) and the reachable fraction has the same limit.

## All-depth lower exponent: a genuine partial wall, not just two remaining states

Take two actual terminal guesses that are all zero at the upper levels and differ only at the deepest layer, initially in pair {00,11}. The entire initialization prefix for the deepest layer is zero, so both of these effective states are retained (G_0 fixes both 00 and 11). The shared incoming stream to that layer is bijective in the top word when the upper initial states are fixed, so every prescribed deepest input prefix has exactly one top prefix. The unordered-pair automaton, with states 01,02,03,12,13,23 (digits are the two register integers), has destinations on 0 and 1:
```
01 -> 02,02
02 -> 03,12
03 -> 03,12
12 -> 23,01
13 -> 23,01
23 -> merge,merge
```
The primitive strongly connected part {01,02,03,12} has word count Theta(lambda^n): combine 02 and03 in its positive eigenvector and obtain lambda^3−lambda²−2=0. Starting at 03 gives that many length-n words remaining inside this part.

Every surviving pair there reaches 03 by a prescribed suffix of at most three bits. Then feed zero to the deepest layer: its member at 00 remains 00 and its member at 11 remains 11. For the first member, the shared output of the preceding layer is now zero at every step, so its state becomes zero after two steps; working backwards up the cascade, all earlier layers become zero after at most 2k steps. Take a fixed suffix budget 2k+3, filling the unused steps with these zeros. Its top bits are determined causally by the desired deepest inputs. Thus at width w=n+2k+3 there is at least one valid full-wall guess and at least one invalid one. Distinct prefixes yield distinct completed words. This gives the lower bound. Mere noncoalescence by itself would not certify partiality at the zero wall.

## Exact depth 2 and 3 checks

Track the state multiplicity vector (initial multiplicities obtained by the staggered terminal-prefix initialization above), updating by the two cascade transitions. There are **556** reachable vectors at depth2 and **39,930** at depth3, including states with no accepted guess. If T is the operator adding the two successor values on functions of vectors and f(v)=1 if 0<v[0]<4^k else0, then the following exact annihilators hold as vector identities:
```
k=2: sum_{j=0}^14 p2[j] T^(17−j) f=0
k=3: sum_{j=0}^69 p3[j] T^(89−j) f=0
```
where p2 and p3 are in the replay below. These certify rational denominators p2,p3 with numerator degree below17,89, respectively. Exact polynomial division gives
```
p2 = E^2 (1-z)^2 (1+z+z²)(1+z+z²+z^4)
p3 = E^3 times a polynomial not divisible by E.
```
The numerators do not have E as a factor. For example the constant-first elimination remainders in their last three positions are (140,98,164) and (297465104883174784,206922905176039168,350862775714157824). Since E is irreducible over Q (rational root test), neither numerator vanishes at its positive root. The upper bound already excludes any nearer pole and any equally close pole of higher order. Therefore the normalized partial fractions have a positive constant contribution at the real dominant pole plus a finite sum of oscillatory contributions of the same order or smaller. A fixed sufficiently long averaging block suppresses every nonconstant unit phase by its geometric sum. It follows that every sufficiently late block of that bounded length contains a coefficient at least c w^(k−1) lambda^w. Finally B_k(w+1)≥B_k(w): append one left zero to the reverse scan, and the all-zero cascade state has itself as its only incoming state under bit0 (verify first layer, then induct). The exact wall multiplicity is unchanged. This converts the block lower bound to a pointwise lower bound, proving the two sharp Theta estimates even without assuming other poles are absent.

### Exact replay (JS, integers only)

```js
const polys={2:[1,-2,1,-6,9,-5,16,-16,12,-19,13,-12,8,-4,4],3:[1,-2,1,-14,24,-16,97,-132,122,-419,446,-576,1211,-1083,1819,-2425,2146,-3950,3483,-3689,5928,-3829,5205,-6039,3554,-5164,3904,-2558,2339,-988,-217,2013,-1745,4761,-5109,4665,-8252,5956,-6962,7989,-5412,6435,-4804,3753,-3051,1418,-1063,-371,738,-1213,1759,-1544,1748,-1485,1224,-1074,680,-486,348,-65,53,19,-103,39,-84,38,-28,28,0,8]};
for(let k of [2,3]){
 let N=4**k;
 const step=(s,b)=>{let t=0;for(let j=0;j<k;j++){
   let a=s>>(2*j)&3,n=((b^Number(a!==0))<<1)|(a>>1);
   t|=n<<(2*j);b=n>>1;
 }return t};
 let tab=[0,1].map(b=>Array.from({length:N},(_,s)=>step(s,b)));
 let initial=Array(N).fill(0);
 for(let g=0;g<N;g++){
  let pref=[],s=0;
  for(let j=0;j<k;j++){
   let a=g>>(2*j)&3,emit=[a&1,a>>1];
   for(let b of pref){a=((b^Number(a!==0))<<1)|(a>>1);emit.push(a>>1)}
   pref=emit;s|=a<<(2*j)
  }
  initial[s]++
 }
 let S=[initial],idx=new Map([[S[0].join(),0]]),edges=[];
 for(let i=0;i<S.length;i++)edges[i]=[0,1].map(b=>{
  let a=Array(N).fill(0);for(let j=0;j<N;j++)a[tab[b][j]]+=S[i][j];
  let key=a.join();if(!idx.has(key)){idx.set(key,S.length);S.push(a)}
  return idx.get(key)
 });
 if(S.length!==(k===2?556:39930))throw Error("state count");
 let p=polys[k].map(BigInt),l=k===2?17:89;
 let v=S.map(q=>q[0]>0&&q[0]<N?1n:0n),z=Array(S.length).fill(0n),seq=[];
 for(let i=0;i<=l;i++){
  seq.push(v[0]);let b=p[l-i]??0n;
  if(b)for(let j=0;j<S.length;j++)z[j]+=b*v[j];
  if(i<l)v=edges.map(([a,b])=>v[a]+v[b])
 }
 if(z.some(x=>x))throw Error("annihilator");
 let num=seq.slice(0,l).map((_,i)=>p.slice(0,i+1).reduce((s,a,j)=>s+a*seq[i-j],0n));
 function divE(a){let r=a.slice(),q=[];for(let i=0;i<r.length-3;i++){
  let t=r[i];q.push(t);r[i]-=t;r[i+1]+=t;r[i+3]+=2n*t;
 }return {q,r:r.slice(-3)}}
 let d=p;for(let i=0;i<k;i++){let {q,r}=divE(d);if(r.some(x=>x))throw Error("E factor");d=q}
 if(!divE(d).r.some(x=>x)||!divE(num).r.some(x=>x))throw Error("pole order");
 console.log({k,states:S.length,remainder:divE(num).r.map(String)});
}
```

## Three neglected historical mechanisms

- [S153 weighted affine-bank obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session153_gadgets_20261103/rewriting/NOTE.md) distinguishes local branching from spectral growth after returning through a state. The same eigenvalue appears at each cascaded interface, while polynomial factors count successive delayed returns.
- [S183 terminal-context laws](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session183_two_branch_frontier_20261104/mining/PROOF.md) shows that terminal marks control whether a local response survives arbitrary preceding context. Our zero-wall suffix explicitly converts a pair separation to a valid/invalid prehistory pair.
- [S250 sixteen-state switch recurrence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session250_sixteen_20261110/SYNTHESIS.md) compresses a recursive function by an exact annihilator rather than guessing coefficients. Here the depth-two terminal register has sixteen states but 556 multiplicity vectors; the observable recurrence has only order17. These are distinct layers.

The earlier free-register variant has 638 and 42,776 vectors and the same pole orders, but different numerator and transient. The corrected initialized replay above certifies the actual fixed-width map. The next obligation is a uniform proof that the pole order is k at arbitrary depth, not just k≤3. General image sparsity alone does not say which periodic walls are physically realized by the impulse.
