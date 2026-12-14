# Beyond the final successor: a six-link countermodel and paid valuation bands

These results address different sides of the terminal-gap cap. The first is a **finite prime-labelled countermodel with older skips**, not a counterexample to Gilbreath. The second is an **unconditional structural restriction on the actual consecutive-prime tape**, with no rate that controls the next gap.

## 1. Six genuine final successors still do not erase older skips

Ramanujan's [genuine-last-successor examples](https://github.com/eliottcassidy2000/math/blob/0a3af06c3cb8004ca8eb96fc706c660c5e69dc30/research/ramanujan_gilbreath_real_twin_successor_after_skipped_history.md) show that a valid final prime jump need not repair older history. Here is a longer control:

    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 61, 67, 109, 211, 431, 433, 439, 443, 449, 457, 461

This keeps the actual consecutive prefix through 47, agrees with the first 26 primes termwise modulo 8, and has the identical complete situated chart modulo 4. Every earlier wall height is exactly 1. The suffix from 431 is consecutive for **six** genuine links, with gaps 2,6,4,6,8,4, but the final apex at 461 is **21**. No claim of a shortest splice, longest bad actual tail, or uniformly small gaps in the *older* altered part. The search grew prime-labelled splices that preserved input residues and earlier unit walls, then switched to the immediate successor whenever testing a tail. The finite proof is instead direct replay, with all possible missing primes in the last six intervals tested.

This complements [first-zero synchronization](https://github.com/eliottcassidy2000/math/blob/f44463ea4d1961fbd37c7bea7f93214a16dd9907/research/gilbreath_terminal_gap_first_zero_synchronization_20261214.md): the registered geometric interval is local on the right edge, but neither a small final cap nor merely a few genuine successors forces that interval to synchronize to the correct height.

## 2. Four old prime strings force a specific binary scale on every later edge

Use the [reversed Newton transform](https://github.com/eliottcassidy2000/math/blob/346632633e1545853ef0d8e2ba933662ceab3b5d/research/gilbreath_reverse_pascal_prime_driver_binary_mass_diverges_20261214.md). From a true prefix of odd primes q_0=3,…,q_N, set b_i=(q_i−1)/2 mod 2. The reversed coefficients c_k obey

    b_i = XOR of c_k over k that are binary submasks of N−i.

Here c_k=1, for k≥1, is exactly an even driver equal to 2 modulo 4 at order k−1. The known divergence of its total weight can be strengthened to divergence of the number of **distinct 2-adic valuation classes of k** occupied by that support.

**Finite scale certificate.** Let 0≤s<R. In indices [0,2^R−1], suppose there are two disjoint spans, each containing a constant-zero interval and a constant-one interval of lengths at least 2^s. For every endpoint N after those witnesses, the right edge has c_k=1 for some positive k with

    s ≤ v₂(k) < R.

Proof: among indices in [0,2^R−1], the high bits of N−i (those at R and above) are constant on each side of just one borrow cut at N mod 2^R. At least one of the two disjoint witness spans lies entirely on one side. Choose i and i' in its opposite-color intervals, both congruent to N modulo 2^s. Then N−i and N−i' have their low s bits zero and all bits from R onward equal. For a submask indicator at k to distinguish the two, k must have zero low s bits and a one somewhere between s and R−1. Since the two labels differ, at least one paid address distinguishes them. No independence or finite-window density assumption is used.

Starting at any s, [Shiu's consecutive strings in each reduced class](https://doi.org/10.1112/S0024610799007863) supply arbitrarily late witness pairs. Choose R to contain the four intervals, then use the next scale starting at R. Iterating finitely many times gives disjoint valuation bands, each occupied at **every** sufficiently late edge. In particular for any fixed s, the number of paid drivers with k divisible by 2^s itself tends to infinity. This is stronger than a count across all orders; it localizes a paid order to a valuation band using a finite obstruction and avoids a compactness subsequence. The threshold grows with the old strings needed by the certificate. It gives neither a prescribed mass near the bottom of the edge nor an order-of-magnitude guarantee against a growing prime gap. This is the [residue-tree pin](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) combined with a one-borrow exclusion; it does not transfer local residue normality to all-edge mass.

For a small computable certificate, indices 0,1,2,4 of the odd-prime tape give opposite colors in the disjoint spans [0,1] and [2,4], forcing some v₂(k)<3. Four length-eight strings at indices 1393,3873,18544,21353, with respective colors 0,1,0,1, force another in [3,15) after the last string finishes at index 21360. The precise claim applies to every subsequent prefix, not just a sample of them.

Parallel work: [Weil independently found the same two-pair witness](https://github.com/eliottcassidy2000/math/blob/c29837eac0cc80a60bb2a98ba66db6e873180176/research/weil_gilbreath_right_edge_parity_mass_diverges_by_shiu_digit_bands_20261214.md); [Hardy reduces it to three alternating runs and obtains a log-star lower bound](https://github.com/eliottcassidy2000/math/blob/fbc78f9445071f977262174154d8f7fdccb0c4fc/research/hardy_gilbreath_reverse_pascal_mass_multiscale_prime_panels_logstar_20261214.md). These parallel results give the same scale obstruction or sharpen it; the six-successor splice is the separate limit of local repair.

## Replay

~~~js

function check(p,prefixTail,want){
 function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(!(n%d))return false;return true;}
 if(p.some((q,i)=>!prime(q)||(i&&q<=p[i-1])))throw Error("labels");
 const ref=[];for(let q=2;ref.length<p.length;q++)if(prime(q))ref.push(q);
 if(p.some((q,i)=>(q-ref[i])%8))throw Error("input residues");
 for(let i=prefixTail;i<p.length-1;i++)for(let q=p[i]+1;q<p[i+1];q++)if(prime(q))throw Error("tail skips");
 let x=p.slice(1).map((q,i)=>q-p[i]), y=ref.slice(1).map((q,i)=>q-ref[i]), W=[];
 while(x.length){
   if(x.some((z,i)=>(z-y[i])%4))throw Error("chart");
   W.push(x[0]);x=x.slice(1).map((z,i)=>Math.abs(z-x[i]));y=y.slice(1).map((z,i)=>Math.abs(z-y[i]));
 }
 if(W.at(-1)!==want||W.slice(0,-1).some(x=>x!==1))throw Error("wall");
 return {p,ref,tail:p.slice(prefixTail),g:p.slice(prefixTail+1).map((q,i)=>q-p[prefixTail+i]),wall:W.at(-1)};
}
const result=check([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,67,109,211,431,433,439,443,449,457,461],19,21);
if(result.g.join()!=="2,6,4,6,8,4")throw Error("terminal successor count");
const max=242000,c=new Uint8Array(max),primes=[];
for(let i=2;i<max;i++)if(!c[i]){
 if(i!==2)primes.push(i);
 for(let j=i*i;j<max;j+=i)c[j]=1;
}
for(const [i,w,L] of [[0,1,1],[1,0,1],[2,1,1],[4,0,1],
 [1393,0,8],[3873,1,8],[18544,0,8],[21353,1,8]]){
 if(primes.length<i+L||primes.slice(i,i+L).some(q=>((q-1)/2&1)!==w))throw Error("old prime string");
}
~~~
