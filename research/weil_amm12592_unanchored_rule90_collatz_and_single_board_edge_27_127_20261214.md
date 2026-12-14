# An AMM fair-bit pairing on unanchored Rule 90 rails, and the exact boundary of a 127-board

The [March 2026 Monthly problem 12592](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3) asks for one fair output from independent flips of unknown bias, with a deadline governed by the first constant run. The repository's [Bernstein-spine work](https://github.com/eliottcassidy2000/math/blob/bc4488bca5dcd14490db86ef8b665c02e91dfc65/07-reflections/amm12592-C-eq-1-szego-rigidity-kills-all-periods-not-divisible-by-6-opus-S4.md) distinguishes integer type counts from a physical decision tree and records the slope-one quantifier correction. Here is a different observation model: a Rule 90 rail gives only relative bits, not the first bit. The same refusal to replace a realizable response by its span gives a sharpened exact boundary restriction on a signed wall board.

## 1. An anchor-free AMM rule: at most 2n+1 hidden symbols

Let X_0,X_1,... be independent bits with a common unknown bias strictly between zero and one, and observe only A_i=X_i XOR X_(i+1). A prefix of these observations recovers the source word up to global complement. Let n be the first constant run length. Choose B, a power of two, so B≤n<2B. The first B hidden symbols are all one value a; in the next B positions let h be the number different from a. Read these 2B symbols up to complement using 2B−1 rail comparisons.

* If 0<h<B, the relative B-bit suffix is nonconstant. In each cyclic rotation orbit, sort its distinct words lexicographically and pair neighboring positions in that list. The orbit size is an even divisor of B, so the two orientations of each pair can be assigned opposite outputs. For either value a the two hidden source prefixes have identical counts of zeros and ones; both remain in the same dyadic bucket. This is exact type-class pairing, not an asymptotic balancing argument.
* If h=B, the hidden prefix is a^B followed by (1−a)^B. Take one extra observation and output whether the next hidden symbol differs from a. Exchanging the two initial halves keeps the hidden type counts fixed and reverses the output without touching the further symbol. This too is an involution inside the same bucket.

The algorithm is deterministic from the rail comparisons, and fair for every bias, even conditional on the dyadic bucket. It stops by 2B+1≤2n+1 hidden symbols, i.e. by 2n rail comparisons. The exceptional branch really needs that additional symbol if every bucket must balance on its own: at horizon 2B the equal-zeros/equal-ones Bernstein type in this bucket consists of one single complement orbit. Any output assignment to that orbit gives a nonzero coefficient at this type; different types cannot cancel identically in the bias. At n=1 even without bucketwise balance, no complement-blind deterministic fair algorithm can always stop after two hidden symbols. At bias 1/2 the unique accepted two-symbol orbit {01,10} already consumes half the mass. All other leaves must have the opposite output (every finite leaf has positive probability), which would give bias-dependent output probability 2p(1−p) away from 1/2. This does not change the original Monthly problem's model, in which the initial symbol is observed.

## 2. The exact two Rule 90 rails, and where Collatz is and is not a source

Use consecutive odd primes p_i and their binary labels X_i=(p_i−1)/2 mod 2. Let S shift the address. Since |a−b|=a+b mod 2, the row-N half-gap parities are Y=(1+S)^(N+1)X. (Equivalently, this is Rule 90 in one-sided coordinates.) Over F₂:

    N=127:  Y=(1+S^128)X.
    N=27:   Y=(1+S)^28 X = Σ_(j=0)^7 S^(4j)X.
            (1+S^4)Y = (1+S^32)X.

Thus at 127 each stride-128 phase is already an unanchored adjacent-comparison rail. At 27 two neighboring **stride-four** reads cancel their seven common taps, giving the adjacent comparison along the stride-32 rail. A whole uncancelled stride-four rail at 27 has a seven-bit kernel: a zero record on a two-sided rail means the underlying word is 8-periodic with even weight in a period. This follows by adjoining successive eight-term rows, which forces period eight, and by checking the parity of one period. A stride-128 rail at 127 has just the one complement ambiguity. The cancellation at 27 therefore changes which rail is read; it does not recover the seven lost marks.

Under an independent common-bias *source model* the coin pairing on either extracted rail is exact, despite consecutive comparisons within that rail overlapping in one hidden symbol. Actual consecutive-prime mod-four labels have not been shown to follow that model. In particular this proves no unconditional prime extraction or control of a prime run.

The [Collatz 27 cylinder / Mersenne reattachment](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/collatz_first_drop_27_and_mersenne_reattachment_20261209.md) supplies an exact symbolic contrast. For the shortcut map x↦x/2 if even and x↦(3x+1)/2 if odd, every length-L parity history is exactly one class mod 2^L: the two inverse branches append one binary choice, or one can lift a source class by 2^L and see the last state parity flip since the previous multiplier is odd in the numerator. Thus Haar-random 2-adic seeds supply independent fair parity bits, not a fixed integer orbit. One can even plant arbitrary finite relative rail words by first choosing the unobserved anchor and filling all unused parity addresses, then reconstruct a positive seed by its residue. For the literal starting integers, 27 starts 1101 (first run n=2), whereas 127=2^7−1 starts 11111110 (n=7). The older [mod-27 scheduled clock](https://github.com/eliottcassidy2000/math/blob/bc4488bca5dcd14490db86ef8b665c02e91dfc65/05-knowledge/results/cauchy_collatz27_moore_pythagorean_elliptic_group_dictionary_20261212.md) has its own finite memory and does not predict these actual binary itineraries. Neither the Haar correspondence nor the rail extraction bounds the multipliers, stopping times or actual prime-color frequencies.

## 3. A saturated 127-board is still missing exact endpoint pairs

Take the all-positive path gauge of the [saturated coexisting-layer bank](https://github.com/eliottcassidy2000/math/blob/bc4488bca5dcd14490db86ef8b665c02e91dfc65/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md). Use N=2^s−1 with s≥3 and B=(N−1)/2 (this B is independent of the extractor bucket). Put independent physical comparison reversals in the selected backward layers a=N−2^b, 0≤b<s. Let c_j be the exact signed coefficient of source j. Then the complete joint image on the first two and the last two sources is

    c_0,c_N ∈ {−1,+1},
    c_1−c_0, c_(N−1)−c_N ∈ {−(N−1),−(N−3),...,N−1},

with every listed choice simultaneously attained. In particular c_0=+1 forbids c_1=−N, even though c_1=−N is allowed on a different board. Likewise c_0=−1 forbids c_1=+N. The endpoint obstruction is joint and stronger than the separate obvious coefficient bounds.

For proof, a path to source 1 has exactly one rightward move at a time t∈{1,...,N}. Its sign is c_0 times a suffix product of the relative signs on lanes 0 and 1 at each marked layer that t has reached. Routes agree in sign within each interval of crossing times cut by those marked layers. The last marked layer is N−1, so the final interval is the unique crossing at t=N and its sign is exactly c_0. For the other intervals, their signs can be assigned arbitrarily: each is a successive suffix product, whose desired value sets the adjacent sign ratio. These intervals have lengths B,2^(s−2),...,1. The powers of two give every subset sum from 0 through B; optionally taking B itself extends the range to 2B without a gap. The independent signed sum is therefore every even integer in [−2B,2B]. Reflect for the opposite end. The marked layers start at B≥3, so the gate lanes {0,1} and {a−1,a} are disjoint on every selected layer, making both edges independent within this four-coordinate image.

At depth 127 the difference c_1−c_0 ranges over the even integers −126 through 126. This is not a characterization of all interior coefficients. In particular the known order-three mod-3 saturation at this depth concerns the span of interacting boards, not one simultaneously prescribed board or the one chosen by a prime tape. The integer edge rule remains in force regardless of that saturation.

## Exact checks

```js
const comp=w=>w.replace(/[01]/g,b=>b==="0"?"1":"0");
function read(w,B){
 const a=w[0], s=w.slice(B,2*B).split("").map(b=>+(a!==b)).join("");
 if(w.slice(0,B).split("").some(b=>b!==a)||!s.includes("1"))return null;
 if(!s.includes("0"))return w.length>2*B?+(w[2*B]!==a):null;
 let orbit=[],u=s;
 do {orbit.push(u);u=u.slice(1)+u[0];}while(u!==s);
 orbit.sort();return orbit.indexOf(s)%2;
}
function auditCoin(){
 let n=0;for(const B of [1,2,4,8]){let count=Array.from({length:2*B+2},()=>[0,0]);
 for(let mask=0;mask<(1<<(B+2));mask++){
   const a=mask&1?"1":"0",q=((mask>>1)&((1<<(B+1))-1)).toString(2).padStart(B+1,"0");
   const w=a.repeat(B)+q,b=read(w,B);if(b===null)continue;
   if(read(comp(w),B)!==b)throw Error("orientation leaked");
   count[[...w].filter(v=>v==="1").length][b]++;n++;
 }
 if(count.some(([a,b])=>a!==b))throw Error("unbalanced");
 }return n;
}
function auditEdge(){
 let out=[];
 for(let s=3;s<=7;s++){
  const N=2**s-1,B=(N-1)/2,A=Array.from({length:s},(_,i)=>N-2**(s-1-i)),o=[new Set(),new Set()];
  for(let a=0;a<(1<<s);a++)for(let b=0;b<(1<<s);b++){
   const sign=j=>j%2?-1:1, c0=sign(a.toString(2).replace(/0/g,"").length);
   let c1=0;for(let t=1;t<=N;t++){
     let e=1;for(let i=0;i<s;i++)e*=sign((t<=A[i]?b:a)>>i);c1+=e;
   }
   o[+(c0>0)].add(c1);
  }
  for(const c0 of [-1,1]){const got=[...o[+(c0>0)]].sort((a,b)=>a-b);
   const want=Array.from({length:N},(_,i)=>c0-2*B+2*i);if(got.join()!==want.join())throw Error("wrong edge image");}
  out.push([N,o.map(q=>q.size)]);
 }return out;
}
function collatz(x,k){let w="";for(let j=0;j<k;j++){let b=x%2;w+=b;x=(b?3*x+1:x)/2;}return w;}
console.log(auditCoin(),auditEdge(),collatz(27,9),collatz(127,9));
```

The replay checks 1,096 bucket words and the complete boundary image through depth 127. The two independent uses of complementation are a type-class symmetry of a probabilistic model and a relative-sign identity in a single deterministic board, not interchangeable dynamical laws.
