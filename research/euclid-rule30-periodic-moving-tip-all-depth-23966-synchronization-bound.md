# Rule30 moving synchronization: periodic tip certificates imply unconditional large-depth contraction

Dec 22, 2026. Extends [Hadamard's finite moving-front envelope through4096](https://github.com/eliottcassidy2000/math/blob/5d15fcec92da0b11023c27a2ae1a975a20a8afea/research/hadamard-rule30-moving-synchronization-front-width4096.md), [all-depth right-tip run veto](https://github.com/eliottcassidy2000/math/blob/5ad19ce705bcfde56c880e354df6afbdca843fd8/research/euclid-rule30-moving-right-edge-universal-seven-step-run-veto.md) and [edited pulse D](https://github.com/eliottcassidy2000/math/blob/eac34b6c128af74ca7db417d6605b63cd6993910/research/euclid-rule30-two-flip-no-bad-basin-recurrent-compiler-depth512.md). The result has a useful infinite quantifier over depth, though not a uniform linear asymptotic or basin-safety theorem.

## 1. Exact right-tip factor allows a whole synchronization chain

Let D=11111011101101110111011011011001100000111111000111000111. For a bad or ordinary candidate born at width b, the raw input reference is F^(b-1)(D), length 56+2(b-1). The four-state inverse digit is synchronized by any substring 0·1^(3k+1)·0·e, final bit e arbitrary (Hadamard's proof). On any common input suffix the first such word makes the emitted output suffix identical to reference; if it finishes by the penultimate input cell, the terminal digit has both bits zero. This proves the greedy front lower bound J(b) on cleared layers.

For a FIXED width m, store the first m bits of the right-reversed tip r_j of F^j(D). This evolves by the exact autonomous map
    H_m(r)[d]=r[d-2] XOR (r[d-1] OR r[d]),
with outside-right bits zero. Suppose the finite tip enters a cycle of period P by time mu. Let w_s be the corresponding tip read in time order (reverse r, i.e. left-to-right), and list every completed synchronizing substring with start and end indices in 0..m-1.

The start of the top-layer right window is at absolute address A=56+2(b-1)-m. At layer ell below that (projected time j=b-1-ell), its full m-bit tip starts at A-2ell, since the reference shrinks by two cells per layer. Keep a synchronization frontier at A+t, t initially0. For phase s=(b-1-mu) mod P and each successive ell, find the first reset in w_(s-ell mod P) whose start is at least t+2ell. If its end e is <=m-2, set t=e-2ell and continue. Otherwise stop. The 2ell corrections keep the **same absolute origin**; without them an apparent reset may lie in a prefix not yet known common.

If s_*(m) is the minimum number of successful layers over all P starting phases, then for **every** b>=max(mu+s_*(m),ceil((m-56)/2)+1), J(b)>=s_*(m). Proof: at each of the first s_* layers, j>=mu, the full first raw word is long enough to contain the chosen window, and the true tip is one of the certified phases. At the first layer, the common input includes the chosen right window. Induct on the absolute synchronization frontier. The greedy full-row front, starting at zero, cannot arrive later than this restricted-window front. This argument does not inspect any recurrent-state bank; it works for arbitrary lower-layer digit states with the common input reference.

Thus one finite periodic-tip certificate gives a lower bound valid at **arbitrarily large depths**, not only depths up to the width of the tip.

## 2. Literal phase table

For m<=131072, exact Floyd cycle detection gives the following preperiods and periods, followed by explicit deterministic synchronization through each phase. For 262144 I simply advance exactly393216 steps and verify the 32-cycle (a sufficient preperiod, not claimed minimal).

| m | periodic by mu | P | min layers s_* | max layers | depth threshold |
|---:|---:|---:|---:|---:|---:|
|32|30|8|2|4|32|
|64|67|8|3|6|70|
|128|142|8|9|15|151|
|256|270|8|23|29|293|
|512|605|16|46|53|651|
|1024|1249|16|94|103|1343|
|2048|2572|16|192|199|2764|
|4096|5312|16|383|398|5695|
|8192|10873|16|752|767|11625|
|16384|21841|16|1502|1517|23343|
|32768|43896|16|2980|2995|46876|
|65536|87382|16|5965|5980|93347|
|131072|174454|32|11937|11968|186391|
|262144|393216 (sufficient)|32|23966|23997|417182|

At the largest tip the 32 chronological phase counts are 23994,23995,23996,23997,23966,23967,...,23993. These are actual paths in the autonomous tip, all phases checked, not numerical mean contraction. The period 16 to 32 transition is retained. For an independent finite check, literal forward rows at widths b=651,652,659,666 with the last512-cell window give respectively 52,53,52,51 cleared layers, agreeing with the corresponding tip phases.

Together with Hadamard's exact J(b)/b>=11/64 for 512<=b<=4096, the table proves J(b)>=b/36 for **every 512<=b<=862776**, without generating complete rows at those giant depths. Indeed the smallest ratio s_*/(next threshold-1) among the listed large intervals exceeds 1/36 (the smallest is 11937/417181>0.0286), and the last certificate has 36*23966=862776. For EVERY b>=417182, with no upper limit, at least23966 lowest layers are guaranteed to clear.

This does **not** prove a positive fraction for arbitrarily large b. It is an all-depth absolute bound and a large rigorous linear interval. Also the contraction theorem does not supply phase safety beyond the independently certified 4096 bank.

## 3. Exact arbitrary-state reset DP audit

As a separate check of whether changing the synchronizing menu would help, I computed for each input row up to4096 the earliest full-state merge of the four-state inverse automaton from every start t, over all 15 nonempty subsets. Backward recurrence: if applying the current bit makes a subset singleton, its merge time is t; otherwise inherit next-time value of the image subset. A second backward DP computes the last differing output time rather than full-state merge, allowing common output to start earlier if possible. Substituting either exact front for Hadamard's reset substring front produces IDENTICAL J(b) and W_sync(b) through4096. In particular J(4096)=785, W_sync(4096)=3311, worst fraction11/64 at704. This rules out the simplest stronger single-layer synchronization menu as a way to improve that finite envelope. It does not rule out preserving correlations between different hidden layers instead of resetting each independently.

## 4. Reproducible certificate (JS)

```js
const D="11111011101101110111011011011001100000111111000111000111";
function cert(m,fast=false){
 let mask=(1n<<BigInt(m))-1n,x=0n;
 for(let i=0;i<Math.min(m,D.length);i++)if(D[D.length-1-i]==="1")x|=1n<<BigInt(i);
 const H=v=>((v<<2n)^((v<<1n)|v))&mask;
 let mu,P,z;
 if(!fast){
   let a=H(x),b=H(H(x));while(a!==b){a=H(a);b=H(H(b));}
   mu=0;a=x;while(a!==b){a=H(a);b=H(b);mu++}
   z=a;P=1;b=H(z);while(b!==z){b=H(b);P++}
 } else {
   mu=Math.ceil(1.5*m);z=x;for(let i=0;i<mu;i++)z=H(z);
   P=1;let y=H(z);while(y!==z&&P<65536){y=H(y);P++}
   if(y!==z)throw Error("unverified period");
 }
 let start=z,bank=[];
 for(let i=0;i<P;i++){
   let w=z.toString(2).padStart(m,"0"),reset=[];
   for(let t=0;t<m;){if(w[t]==="0"){t++;continue}let a=t;while(t<m&&w[t]==="1")t++;
     if(a>0&&(t-a)%3===1&&t+1<m)reset.push([a-1,t+1]);
   }
   bank.push(reset);z=H(z);
 }
 if(z!==start)throw Error("orbit");
 let counts=[];
 for(let s=0;s<P;s++){
   let t=0,l=0;
   for(;2*l<m-1;l++){
     let list=bank[(s-l%P+P)%P],lo=0,hi=list.length,start=t+2*l;
     while(lo<hi){let u=(lo+hi)>>1;if(list[u][0]<start)lo=u+1;else hi=u}
     if(lo===list.length||list[lo][1]>m-2)break;
     t=list[lo][1]-2*l;
   }
   counts.push(l);
 }
 let min=Math.min(...counts),max=Math.max(...counts);
 return {m,mu,P,min,max,threshold:Math.max(mu+min,Math.ceil((m-56)/2)+1),counts};
}
for(let m=32;m<=262144;m*=2)console.log(cert(m,m===262144));
```

## Three older mechanisms

- [Gilbreath remote spike after a periodic wheel tail](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/research/gilbreath_remote_spike_after_periodic_wheel_tail_20261214.md): a fixed recurrent boundary clock certifies arbitrary later times, but not actual prime behavior. Here finite tip periodicity gives a genuine later-depth statement by a precise moving coordinate.
- [August trace torsor, right-edge odometer, and moving observer](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/07-reflections/sop-trace-torsors-rule30-odometer-and-moving-observer-codex-20260815.md): fixed-width edge readings and moving observations have different geometry. Here the right-tip phase explicitly changes by -1 per layer, and the observed origin shifts by2, rather than reading the expanding center.
- [Catalan Angry Bird Sierpiński six-phase 2-adic tail](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/research/shannon-angry-bird-catalan-sierpinski-six-phase-two-adic-tail.md): phase can stabilize as precision grows, but the real-growth and periodic coordinates are separate. Our period16 persists across many doubled tip widths, then becomes32; min phase-specific contraction is computed rather than inferred from this period.

Next proof target: derive a uniform linear bound on tip settling time and uniform positive density of these chained synchronizations as width grows, not just extend the table. This would give a genuinely all-depth fraction by the same phase argument. Independently, bad-basin safety remains open beyond4096. No Rule30 center prize conclusion.
