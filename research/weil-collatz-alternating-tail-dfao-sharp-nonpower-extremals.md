# Exact non-power extremals in the alternating-tail Collatz DFAO class

**PROVED for every state budget, conditional only on the already proved alternating-tail height bound (also recalled below).** Extend [Hadamard's sharp all-state tail-height theorem](https://github.com/eliottcassidy2000/math/blob/5a3351d9bf37a021046cb1620c12c72e66c93000/research/hadamard-collatz-automatic-periodic-sources-six-state-pairgraph-sharp-height.md) and [Heraclitus's powers-of-two state law](https://github.com/eliottcassidy2000/math/blob/a6438b67eaa9ed327cf78ca665c99d82718db8c1/research/heraclitus-collatz-powers-two-exact-normalized-dfao-state-law.md). The two largest **non-power-of-two** positive sources with eventually alternating parity, normalized MSB-first binary DFAO size <=m, are exactly:
- m=4: 10,5.
- m=5: 170,160.
- every m>=6: (2^T-2)/3 and (2^(T-1)-1)/3, where T=2^(m-2)+1.
There are no nonpowers when m<=3. The maximum over all sources in this class remains the power 2^T, and second overall is 2^(T-1). The state-three through state-seven finite census agrees. This does not assert a bound on nonalternating tapes, unknown cycles or arbitrary Collatz orbits.

The new mechanism is exact automaton size under ONE marked alteration of the maximal-height powers-of-two tape. At the maximal time it is the distinction between a singleton prefix class, a filled short suffix cell, and a genuine new state. In particular the non-power runner-up is not obtained by blindly decrementing a binary exponent.

## 1. Height and inverse upper estimates
For positive shortcut Collatz T_map(x), an eventually alternating tape must eventually hit 1 or 2: the repeated two-step affine map has contraction 3/4, and an infinite positive integer orbit in that affine branch must be its fixed point. In the normalized DFAO, if a tape is not globally alternating, the initial state cannot occur at any positive canonical prefix (arbitrarily many leading zeros would force the global alternating word). There are at least two persistent positive-address states of distinct parity output. Every proper nonempty prefix of the last exceptional binary address must be transient; otherwise a persistent occurrence reproduces its bad suffix at an arbitrarily large address. These states are distinct by the absence of cycles. So last exceptional positive address has bitlength <=m-2. The orbit therefore hits {1,2} within 2^(m-2) steps and first reaches 1 within T=2^(m-2)+1.

A reverse path from 1 of length t with k genuine odd inverses has end height <2^t/3^k when k>0: doubling is exact, odd inverse (2y-1)/3 costs strictly more than a factor 1/3. A nonpower must have k>=1. For exactly one odd inverse after l initial doublings, its integrality requires l odd, and l>=3 to avoid the already visited 1↔2 cycle. Writing r=t-l-1>=0 for the final doublings,

    x=(2^t-2^r)/3,  r=t-l-1,
    parity tape: zeros except for one 1 at r before the alternating tail starting at t.

For t=T odd, r is odd, 1<=r<=T-4. For t=T-1 even, r is even and may be zero. Thus the largest candidate nonpower is the single odd inverse at r=1,t=T; the largest candidate from any shorter first-hit time is r=0,t=T-1. All candidates with >=2 odd inverses are strictly smaller than the latter for m>=4, since 2^T/9 < (2^(T-1)-1)/3. The only possible obstruction to the runner-up is therefore other single-odd paths at t=T.

## 2. Full minimal-state law for the maximal-time single-odd paths
Write h=2^L with L=m-3, T=2h+1 (m>=4). For the unmodified maximal power tape f(n)=1[n>=T and n odd], every positive prefix address n in interval I_j=[2^j,2^(j+1)-1], 0<=j<L, has root output zero and the following shared future output on a nonempty suffix:
- suffix ends in 1 and its length k>=L-j+1: output 1;
- otherwise output 0.

This is because the address *before* the final digit must reach h and dyadic h aligns every threshold block. For n>=h every nonempty suffix has ordinary final-digit output; the two root outputs produce the two terminal states. The initial leading-zero state is separate, giving L+3=m total.

Choose one legal odd r, 1<=r<=T-4, and change f(r) from 0 to 1. Its true source is the one-odd inverse above. Let B=bitlength(r). The exact normalized minimal number of states is

    m + B-1       if r<h,
    m + L-2       if r>=h.

(In the second case L>=2 automatically for legal r.) Proof by suffix-equivalence, not just an automaton upper bound:

Only the root at address r and its proper nonempty canonical prefixes have changed behaviors. For an ancestor n in I_j, the changed suffix occurs at length ell=B-1-j and ends in 1. This is below the old bulk threshold k0=L-j+1. The future signature still has its first *permanently full* final-1 layers from k0 onwards, except when ell=1=k0-1, in which that layer has just one final-1 suffix and filling it advances the bulk threshold to 1. Thus:
- If r<h, all proper ancestor anomalies are distinct from every other old or new signature: the last modified layer is isolated from the bulk by >=1 zero layer, and the bulk thresholds distinguish depths. The unique address in I_0 replaces rather than adds a state; the altered root r has unchanged future but changed empty-suffix output, adding a state iff B>1. All other modified classes (I_j with j>=1) retain unmodified addresses, and add one state each. Total extra B-1.
- If r>=h, the altered root switches from terminal output 0 to terminal output 1, adding no state. The ancestor in I_(L-1) has ell=1 and fills the only missing final-1 suffix; it merges into terminal output 0. All smaller-depth ancestors have ell>=2 and fill only one of 2^(ell-1) final-1 suffixes in the immediately preceding layer, so their irregular signatures are distinct. The I_0 ancestor replaces its singleton, others add one. Total extra L-2.
- No anomalous positive-prefix state equals the initial state: for any positive prefix, all sufficiently long suffixes are plain final-digit output, while initial can use arbitrarily many leading zeros to reproduce a fixed exceptional address.

These are actual necessary and sufficient state counts. In particular r=1 always fits, removing no extra states. For m=5 (L=2), r=5 also fits and gives 160; r=3 requires one extra state. For m>=6 (L>=3) the ONLY one-odd path of maximal first-hit time fitting m states is r=1.

For t=T-1 and r=0, the tape of the power 2^(T-1) is changed only at address zero. The positive-address equivalence unchanged; its initial output changes but the leading-zero loop and all other transitions remain. There are still exactly m states: the threshold floor h is unchanged, by the same interval calculation (the global final-digit phase is reversed). The seed (2^(T-1)-1)/3 is thus admitted. It is the runner-up for m>=6 by the inverse estimate and one-odd law, except m=5 where r=5 gives 160 above it. This proves all assertions.

## 3. Archive connections
- [Twelve-even inverse budget for triple-free joins](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/research/collatz-twelve-even-inverse-budget-triple-free-eight-joins.md): separates physical even packet lengths from odd inverse multipliers; here extremal height permits only one odd inverse.
- [Threshold parity first gap and three-copy crop](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/research/collatz-threshold-parity-first-gap-and-three-copy-logarithmic-crop.md): distinguishes interval-position information from parity readout; here equal future thresholds and empty-suffix parity are separate state information.
- [Gilbreath dyadic packet sliding register](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/research/gilbreath-dyadic-packet-cut-sliding-register.md): only the actual marked impulse changes across a common binary tail; here one exceptional address changes precisely the canonical prefix chain. The mechanism is exact in each model, not a substitution of one problem for the other.
[Principia frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) remains read-only; QPOLY and arbitrary automaticity remain open.

## 4. Exact replay
2036 individual maximal-time single-odd paths at budgets 4..13, and 35,664 actual inverse seeds through first-hit length33 (all 1..7-state alternating-tail candidates by the height bound). Exact trie minimization counts 2,4,9,29,88,213 for budgets 2..7. It verifies the first two nonpowers (m=6: 43,690 and 21,845; m=7: 2,863,311,530 and 1,431,655,765).
```js
function minStates(pre,phase){
 let D=[];for(let i=1;i<pre.length;i++)if(pre[i]!==+(i%2===phase))D.push(i);
 if(!D.length&&(pre[0]??+(phase===0))===+(phase===0))return 2;
 let preSet=new Set;for(let i of D)for(let k=i;k;k>>=1)preSet.add(k);
 let mp=new Map,ids=new Map,end0=+(phase===0),end1=1-end0;
 mp.set([0,end0,end1].join(),0);mp.set([1,end0,end1].join(),1);
 for(let n of [...preSet].sort((a,b)=>b-a)){let key=[pre[n]??+(n%2===phase),ids.get(2*n)??end0,ids.get(2*n+1)??end1].join();if(!mp.has(key))mp.set(key,mp.size);ids.set(n,mp.get(key))}
 return mp.size+1
}
let tests=0;
for(let m=4;m<=13;m++){let L=m-3,h=2**L,T=2*h+1;
 for(let r=1;r<=T-4;r+=2){let pre=Array(T).fill(0);pre[r]=1;let k=minStates(pre,T%2),B=Math.floor(Math.log2(r))+1,expect=m+(r<h?B-1:L-2);if(k!==expect)throw Error(JSON.stringify({m,r,k,expect}));tests++}
}
let seen=new Set(["1"]),queue=[[1n,0]];
for(let i=0;i<queue.length;i++){let [n,t]=queue[i];if(t>=33)continue;
 for(let x of [2n*n,...((2n*n-1n)%3n===0n?[(2n*n-1n)/3n]:[])]){if(x<=0n||seen.has(String(x)))continue;seen.add(String(x));queue.push([x,t+1])}
}
let max={};for(let [n,T] of queue){let v=n,pre=[];while(v!==1n){pre.push(Number(v%2n));v=v%2n?(3n*v+1n)/2n:v/2n}
 let m=minStates(pre,pre.length%2);if(m<=7)for(let k=m;k<=7;k++){if(!max[k])max[k]=[];max[k].push(n)}
}
let result={};for(let [m,a] of Object.entries(max)){a.sort((x,y)=>x>y?-1:x<y?1:0);let non=a.filter(x=>(x&(x-1n))!==0n);result[m]={count:a.length,non:non.slice(0,2).map(String)}}
console.log({tests,inverseSeeds:queue.length,result});
```
