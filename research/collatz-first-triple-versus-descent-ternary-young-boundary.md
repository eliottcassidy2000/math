# First descent versus first 111: an exact ternary Young boundary

This extends the [same-seed switching atlas](https://github.com/eliottcassidy2000/math/blob/5b52282aa60bd1ec06db15d6025bb0e5f5372606/research/collatz-fast-pair-finite-descent-atlas-ghost-five.md) and [marked native-guard composition](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/collatz_carry_interfaces_20261004.md). It separates the two first hits, in the same spirit as the [Gilbreath collar where an earlier hole survives later folds](https://github.com/eliottcassidy2000/math/blob/244f9a53000ee9ef17277e7153e058ac3443d909/research/ramanujan-gilbreath-cutoff-holes-never-heal.md).

## Three continuing branches and a terminal gate

For T(n)=n/2 on evens and (3n+1)/2 on odds, scan parity until the first strict descent below the original n or the first 111. Before a triple, every completed odd run and its next even edge is encoded by one token
\[
 Z=0,\quad S=10,\quad F=110.
\]
These have lengths 1,2,3 and odd counts 0,1,2. A fourth prefix-code leaf 111 terminates. This is a ternary continuation tree, not a three-to-one arithmetic map. It is also a zero-delimited version of the no-three-active-digits (tribonacci/Zeckendorf-type) representation. Repeated zeros are single Z branches.

Write a,b,c for the counts of F,S,Z. The log of the multiplicative coefficient is
\[
 a\log(9/8)-b\log(4/3)-c\log 2.
\]
The eligible first-drop boundary in this Ferrers ledger is
\[
 a=\left\lfloor\frac{b\log(4/3)+c\log2}{\log(9/8)}\right\rfloor:
\]
on or below it (except the empty word), the coefficient is strictly below one. Check the boundary at the **first** offending prefix. Inside S or F the odd steps only rise, so the first coefficient downcrossing can occur only at the closing zero. Order matters even when the endpoint is identical in this count ledger: three F tokens then one S stay above the boundary, whereas S then the three F tokens hit it immediately. In the same-seed affine chart actual strict descent at a finite prefix is the additional signed-height check, not an assumption that a coefficient alone settles every small lift.

It is false that strict descent always precedes a triple. Every n≡7 mod 8 starts with 111 and strictly rises through that block. Conversely the cylinders from the switching atlas give exact drops before triples. The boundary distinguishes two genuine outcomes instead of deleting the triple branch.

## Exact natural density of the race

The natural density of n for which **actual strict descent beats 111** is
\[
 0.857061842941278\ldots .
\]
The complementary race, triple before drop, has density \(0.142938157058722\ldots\). Neither event wins for every n. For any fixed horizon, the parity-prefix bijection identifies all words with uniform residue classes modulo a power of two. For each of the finitely many prefixes, if the coefficient is >1 the actual map is above its seed; if the coefficient is <1, the actual map is below its seed once n exceeds its fixed intercept divided by the contraction gap. Thus in natural density the finite prefix coefficient race and the actual race agree. At cutoff 128 the omitted undecided mass is exactly \(268389953672/2^{128}<8\cdot10^{-28}\), so the two natural densities exist with that numerical precision. No model assumption on a fixed integer's trajectory is used.

Explicitly the drop numerator at 128 is 291643032513679673783474519242155854140 over \(2^{128}\), and the strict upper bound adds 268389953672 to that numerator. The one-way fast rail alone accounts for exactly \(1/7\) of all starts hitting a triple first: sum the probabilities of F^j111. Allowing exactly one S and no Z adds precisely \(1/12544\), from the packets F^a S F^b 111 with a≥3 and b≥0. This explains why the full triple-first density is close to, but strictly above, \(1/7\).

## Sharp exponential count of surviving prefixes

Let \(C_m\) count length-m parity prefixes that have neither 111 nor a first coefficient drop. Let \(\alpha=\log_3 2\). Then
\[
 C_m=2^{(H_*+o(1))m},\qquad H_*=0.3591939955846\ldots .
\]
Thus the undecided density has exact exponential base \(2^{H_*-1}=0.6413545369\ldots\). To derive it, first take token words ending at a boundary. With \(a/m=x,b/m=y,c/m=z\), the constraints are \(3x+2y+z=1\) and \(2x+y\ge\alpha\). Count all endpoint-eligible token permutations by the multinomial entropy. Every word with nonnegative total budget has a cyclic rotation staying nonnegative at all token boundaries: start after a minimum of its partial sums. Rotating loses at most a factor m in the count; any residual suffix of one or two odd steps adds only a fixed factor for the upper estimate. For the lower estimate at every sufficiently large m, choose nearest integer a,b to the maximizing proportions with total odds rounded up via b, and fill c to match length; all three counts remain positive, so rounding changes entropy by o(m).

Without the odds restriction, the entropy optimizer has token probabilities \(\rho^{-1},\rho^{-2},\rho^{-3}\), where their sum is one. As \(\rho<2\), its mean odd count per token is <1, and its odds fraction <1/2. Thus concavity forces the constrained maximum to the odds boundary. There \(y=\alpha-2x,\ z=1-2\alpha+x\) and total token rate is \(u=1-\alpha\). The entropy derivative vanishes at \(y^2=xz\), giving \(x=((2\alpha+1)-\sqrt{1+4\alpha-8\alpha^2})/6\), and \(H_*=(u\log u-x\log x-y\log y-z\log z)/\log 2\). This is a sharp count of cylinders, not a height bound on the unique stabilized lift inside a nested family.

## Exact replay

```js
function race(K){
  let cur=new Map([["0,0",1n]]), drop=0n,triple=0n;
  let pow3=Array.from({length:K+1},(_,i)=>3n**BigInt(i));
  for(let j=0;j<K;j++){
    const next=new Map();drop*=2n;triple*=2n;const H=1n<<BigInt(j+1);
    const add=(s,x,v)=>{const k=[s,x].join();next.set(k,(next.get(k)??0n)+v)};
    for(const [key,amount] of cur){
      const [s,run]=key.split(",").map(Number);
      if(pow3[s]<H)drop+=amount;else add(s,0,amount);
      if(run===2)triple+=amount;else add(s+1,run+1,amount);
    }
    cur=next;
  }
  const remaining=[...cur.values()].reduce((s,v)=>s+v,0n);
  if(drop+triple+remaining!==1n<<BigInt(K))throw Error("partition");
  return [drop,triple,remaining];
}
const v=race(128);
if(v.map(String).join()!=="291643032513679673783474519242155854140,48639334407258789679900087921222403644,268389953672")throw Error("unexpected race bracket");

```
