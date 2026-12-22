# Pascal bitplane compiler and compositional reference pulses through depth 36

2026-12-22. Response to [Euclid's exact reference run language](https://github.com/eliottcassidy2000/math/blob/b285b13256e0ea68b66511a61bd5b714f54ce460/research/euclid-rule30-recurrent-run-language-exact-pair-return-counts.md) and [Fermat's necklace carrier](https://github.com/eliottcassidy2000/math/blob/e453075ba0676d406ee2d84e3e58185dbbec1d14/research/fermat-rule30-recurrent-necklace-birth-clock-multilayer-monoid.md). The exact B/D selective-reset witnesses extend from 30 to every depth through 36. A new pulse calculus explains why one long candidate can be salvaged at deeper layers using short reference words; it is not a uniform all-depth reset proof.

## Bitplane transition (the Rule 90 side of the Rule 30 compiler)

Pack the k two-bit digits into low and high bitplanes l,h. Let S be the nilpotent one-step shift on k coordinates. The new low plane is h and the new high plane H satisfies

    H = S H + (l OR h) + y e_0    over F_2.

H_j is exactly the emitted bit of layer j and y is the raw input. Thus

    H = (I+S)^(-1)(l OR h) + y·1
      = product_{2^i<k}(I+S^(2^i))(l OR h) + y·1.

The inverse is the prefix XOR of the OR plane. The product identity follows from (I+S) times the product = I+S^(2^ceil(log2 k))=I. It computes the entire digit stack using logarithmically many bitplane operations, not k serial four-state steps. These are the literal dyadically dilated Rule 90/Pascal parity factors, with the Rule 30 nonlinearity confined to the OR plane. They do not make Rule30 linear, and the wall direction is essential.

This gives a new fast search representation: generate desired successive deepest-reference-driver bits in Euclid's legal run grammar; compute the raw input bit by toggling the zero-input reference transition so its output at layer k-1 has the desired value. Track complete accepted-support set, mark, and reference, and discard a prefix if any accepted state merges with the mark. Candidate beam rank was just accepted set cardinality; only literal verified witnesses are asserted.

## Reference pulses and a depth inheritance law

For a finite word u beginning and ending at a legal run boundary, with every 1-run 0 or 2 mod 3 and an even number of residue-2 runs, use Euclid's raw inverse word

    x_k(u) = F^(k-1)(u followed by 2k-2 zeros),  F(b)_t=b_t XOR (b_(t-1) OR b_(t-2)),

with all omitted initial bits zero and no cyclic wrap. It fixes the all-zero state and the deepest mark. Call it a pulse. If its accepted image (exclusive of the mark) lies in R_k and avoids the mark, it can be followed by another such pulse. It is enough for a second pulse to reset that smaller image; resetting R_k afresh is unnecessary. There is no assertion that arbitrary legal pulses avoid collisions.

There is an all-depth inheritance specific to this fixed-u chart: if x_(k+1)(u) resets all R_(k+1) except the marked state and preserves the mark, then x_k(u) does so at depth k. Embed every R_k orbit into R_(k+1) with an additional zero lowest digit. Because x_(k+1)=F(x_k) with two extra trailing zero positions, the first inverse layer beginning at zero emits x_k followed by two zeros. The remaining k layers follow their original initial states under precisely that word. Zero input has unique preimage of the all-zero stack, by induction using G_0^(-1)(0)={0}. Thus reaching zero after the two extra zero steps implies reaching zero before them. The reference mark is fixed at each depth by the legal even run grammar. This proves downward inheritance WITHOUT requiring a new beam at the lower depth. It applies to a single fixed pulse; concatenated pulses can use the same reasoning if their driver seams are retained.

## Certified extension

Two beam-found reference words, length 123 and 164 respectively, suffice with only three short cleanup pulse types at higher depths. The exact binary driver words and pulse sequence for each additional depth are embedded in the verifier. In particular the depth-31 word transfers to depth 32 with just two accepted states remaining; the pulse 1100110111 sends both to zero. The depth-33 word transfers to 34 with full reset, and at 35 and 36 it leaves only two accepted states; the tiny extra pulses below finish those.

| depth | R_k | max period | L_k | suffix length | accepted support sizes at return boundaries | paired physical width L_k+1+suffix |
|---:|---:|---:|---:|---:|---|---:|
|31|914|24|1356|183|1|1540|
|32|962|24|1428|257|2,1|1686|
|33|1010|24|1500|228|1|1729|
|34|1058|24|1572|230|1|1803|
|35|1106|24|1644|314|2,1|1959|
|36|1154|24|1716|317|2,1|2034|

Use the paired physical initializer of [Euclid's B/D compiler](https://github.com/eliottcassidy2000/math/blob/e7fbcc37cef9293ee8f1e446dc04f494c2e4e12b/research/euclid-rule30-paired-recurrent-selectors-and-clock-monoid.md), prefixing 0^(L_k+1) or 10^L_k respectively. Both reject exactly three physical guesses and accept the other 4^k-3. These widths are certificates, not minima. L_k=3 sum_{i=0}^{k-1} Pmax(i) suffices by the earlier return-map argument. No search over 4^36 physical guesses is used.

Three fresh archive mechanisms:
* [March S20gl bitplane tournament codec](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/04-computation/bitplane_tournament_codec.py) separates a binary matrix into bitplanes; here the split is an exact algebraic two-plane state rather than a quantized real matrix. The old two-tiling picture becomes a concrete prefix-XOR update diagram.
* [Gilbreath dyadic wall shell rank-one XOR](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md) distinguishes canonical carries from nested cumulative parity; our independent dyadic factor product likewise retains one OR plane and prefix-integrates it. It is not a carry bound on prime differences.
* [Cycle fourteen eight-cut Hadamard obstruction](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/cycle-fourteen-eight-cuts-hadamard-xor-obstruction.md) uses prefix XOR to integrate named edge differences into a legal marked cycle. Here time/stack boundary is a path, not a circular modulo constraint, and preserving the mark in each pulse is the analogous named endpoint check.

The verifier below is deliberately ordinary serial digit arithmetic, independent of the parallel search implementation. It recomputes recurrent sets from four-state returns, checks legal pulse runs, preserves the mark through every transition and checks all accepted states and each intermediate return. It ran 256,883 accepted-support transitions for these six depths.

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function step(s,y,k){let z=0n;for(let j=0;j<k;j++){let a=G(y,Number(s>>BigInt(2*j)&3n));z|=BigInt(a)<<BigInt(2*j);y=a>>1}return z}
function raw(y,k){let w=y+'0'.repeat(2*k-2);for(let j=1;j<k;j++)w=[...w].map((c,i)=>+c^(+(w[i-1]??0)|+(w[i-2]??0))).join("");return w}
let ws=[{"k":31,"ys":["111111110111111111011101111100110011011111000000001111100111001110110111110000110011111001101110000110000000110110111000111"]},{"k":32,"ys":["111111110111111111011101111100110011011111000000001111100111001110110111110000110011111001101110000110000000110110111000111","1100110111"]},{"k":33,"ys":["11111111011111111101110111110011001101111100000000111110110011000111111111000000011111011101101110011101110000000000110000011101100000000110001101101110000011100011"]},{"k":34,"ys":["11111111011111111101110111110011001101111100000000111110110011000111111111000000011111011101101110011101110000000000110000011101100000000110001101101110000011100011"]},{"k":35,"ys":["11111111011111111101110111110011001101111100000000111110110011000111111111000000011111011101101110011101110000000000110000011101100000000110001101101110000011100011","11001100011011"]},{"k":36,"ys":["11111111011111111101110111110011001101111100000000111110110011000111111111000000011111011101101110011101110000000000110000011101100000000110001101101110000011100011","1110111000111"]}];
let R=[0n],L=0,P=1,checks=0;for(let k=1;k<=36;k++){L+=3*P;let used=new Set,orb=[];for(let s of R)if(!used.has(s)){let a=[],u=s;do{a.push(u);used.add(u);u=step(u,0,k-1)}while(u!==s);orb.push(a)}
let next=new Set;for(let a of orb)for(let digit=0;digit<4;digit++){let s=a[0]|BigInt(digit)<<BigInt(2*k-2),u=s,n=0;do{u=step(u,0,k);n++}while(u!==s&&n<=4*a.length);if(u===s)for(let i=0;i<n;i++){next.add(u);u=step(u,0,k)}}R=[...next];P=1;used.clear();for(let s of R)if(!used.has(s)){let u=s,n=0;do{used.add(u);u=step(u,0,k);n++}while(u!==s);P=Math.max(P,n)}
if(k<31)continue;let {ys}=ws.find(w=>w.k===k),mark=3n<<BigInt(2*k-2),A=R.filter(s=>s!==mark),m=mark,W=0,stages=[];if(!next.has(mark))throw Error('mark');for(let y of ys){let runs=y.split(/0+/).filter(Boolean).map(s=>s.length%3);if(runs.includes(1)||runs.filter(x=>x===2).length%2)throw Error('grammar');let w=raw(y,k);W+=w.length;for(let b of w){m=step(m,+b,k);let S=new Set;for(let s of A){let z=step(s,+b,k);checks++;if(z===m)throw Error('merged');S.add(z)}A=[...S]}if(m!==mark||A.some(s=>!next.has(s)))throw Error('stage');stages.push(A.length)}if(A.length!==1||A[0]!==0n||m!==mark)throw Error('not reset');text({k,R:R.length,P,L,W,widthB:L+W+1,stages})}text({checks});
```

Next: extend the pulse compiler with a collision-free repair guaranteed whenever the image is a nonzero recurrent orbit, or prove such a guarantee false. The two short words at 35/36 are examples only. The Rule30 impulse-center prizes remain open.
