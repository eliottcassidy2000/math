# Rule 90 at the Selfridge width loses the two-trit clock

Atlas intake: [finite phase as a mark](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock), the [period-36 Selfridge docket](https://github.com/eliottcassidy2000/each-problem/blob/main/sierpinski-78557/full-period-36-cover-classification.md), and the [older metagraph cellular-automaton work](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/session126_primegame_symmetry_20261031/metagraph_ca/README.md). The Sierpiński triangle is the spacetime of the single impulse under linear Rule 90. The **marked** arithmetic certificate for 78,557 lives on exponents modulo 36. Their carriers can both be drawn with width 36; here are the exact clocks and the missing mark.

## Exact Rule 90 clock

Use a width n=9·2^s periodic ring. In R=F₂[X]/(X^n−1), Rule 90 multiplies by t=X+X⁻¹. Write h=2^s. In characteristic two the modulus is (X^9−1)^h, and X^9−1 is squarefree. At X=1, t=(X+1)²/X has valuation 2, so this component dies after ceil(h/2) moves. At a nonidentity root x of X^9−1, the rule multiplier is nonzero.
* At x of order 3, t(x)=1.
* At x of order 9, t(x)^3=t(x)+1, since x³+x⁻³=1. The cubic Y³+Y+1 is irreducible over F₂, so t(x) has exact multiplicative order 7.
* At all nonidentity roots, t'(x)=1+x⁻² is nonzero. Consequently t⁷−1 has valuation exactly one at each such root. Raising to the 2^j power multiplies that valuation by 2^j, whereas an odd exponent leaves it unchanged. The order on the thickened unit component is therefore exactly 7h.

Thus every state has eventual period dividing 7h and preperiod at most ceil(h/2). The impulse 1 attains both bounds, because its projection to every primary component is a unit. In particular at width 36 the exact preperiod/period of the impulse is **2/28**, not 0/36. At width 18 it is 1/14. The calculation uses the same marked dyadic thickening at all widths 9·2^s; it does not treat simplex rank 18 or 36 as an automaton width by definition.

## Exact missing register for the arithmetic cover

The [Selfridge certificate](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf) has seven named divisor channels. Their individual least periods are 2,4,3,12,18,36,9 for 3,5,7,13,19,37,73. In particular the 37-channel singles out 27 mod 36. The vector of all named bits has least period 36 (its OR alone is the uninformative constant 1). Thus no time-independent decoder of a width-36 Rule 90 trajectory can emit the marked certificate for all late times: a period-28 state bounds the period of every such output.

If an independent finite clock is added, its cycle length must be a multiple of 9: to realize the marked period 36 it must supply the full 3² factor missing from 28. A 9-state clock suffices. Take the four-phase residue of the 28-cycle, combine with the time residue mod 9 by CRT and evaluate the seven divisor channels. This is an exact lower bound in the independent-clock model, not a lower bound on all cellular automata or a proof about the five smaller unresolved multipliers.

## Replay

```js
const classes=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
for(let n=0;n<36;n++){
 let mask=0;for(const [i,[p,d,r]] of classes.entries()){
  const pred=n%d===r,actual=(78557n*2n**BigInt(n)+1n)%BigInt(p)===0n;
  if(pred!==actual)throw Error([n,p]);if(pred)mask|=1<<i;
 }if(!mask)throw Error(n);
}
for(let s=0;s<=6;s++){
 const n=9*2**s, k=BigInt(n),M=(1n<<k)-1n;
 const T=x=>(((x<<1n)&M)|(x>>(k-1n)))^((x>>1n)|((x&1n)<<(k-1n)));
 let x=1n,j=0;const seen=new Map();while(!seen.has(x)){seen.set(x,j++); x=T(x);}
 const a=seen.get(x),period=j-a;
 if(a!==Math.ceil(2**s/2)||period!==7*2**s)throw Error([n,a,period]);
 console.log(n,a,period);
}
```
