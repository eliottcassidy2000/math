# Arbitrary two-offset words in the hot sixth-row parity model

The [depth-six parity theorem](https://github.com/eliottcassidy2000/math/blob/ae716cbd4a0b83c0400a39588c044bdde33f88bf/research/littlewood-gilbreath-depth-six-one-parity-bit-two-offset-bound.md) has a two-offset palette on exceptional components. The [finite extra-wheel obstruction](https://github.com/eliottcassidy2000/math/blob/5aaca4120987ec42c5c821b8eae2a2c75c1ae29f/research/gilbreath-depth-six-two-offset-obstruction-survives-every-finite-wheel.md) prevents replacing it uniformly by one progression. A stronger explicit result is that the **offset word can be prescribed arbitrarily**, with every seam remaining hot and odd. The same two states and four transitions survive any fixed extra wheel after choosing the band levels. Each finite word even admits a conditional consecutive-prime realization.

## Four transitions, one unrestricted bit at each boundary

Represent half-gap B+(x≥3)H+(x mod 3) by x=0,…,5. Take positive B≡0 mod 15 and H≡43 mod 30 with H≥31. State A has six-letter lookahead 200035 and candidate-prime residue 13 mod 15; state B has lookahead 000053 and residue 2. The offset levels assigned to them are 0 and 4.

| transition | emitted eight letters | full advance |
| --- | --- | --- |
| A→A | 20003500 | S |
| A→B | 20003520 | S+4 |
| B→A | 00005300 | S−4 |
| B→B | 00005320 | S |

Here S=16B+4H+8. Each sixth-difference window uses at most the first six letters of the next block, so testing each emitted block with its target lookahead tests every seam. All its sixth outputs have formal slope one, are odd, and at H=43 the minimum is exactly 31. To check the slope, evaluate at H=43 and 73: the absolute-difference calculation is affine for H≥20 by the earlier symbolic bound, and all outputs increase by exactly 30. Hence all permitted H have output above 10. The replay checks every intermediate residue on the 3/5 wheel. The first state can be fixed at A and every subsequent boundary offset then freely chosen.

## Arbitrarily large finite wheels and conditional realization

At every extra odd q>5 in a finite wheel, prescribe B≡0, H≡−2 mod q by CRT, and choose the starting progression anchor to avoid residues 0 and −4. Then S≡0, and the intermediate deviations, including the incoming offset, are **only 0 and 4** on all four transitions (checked below). Thus the *same* choices of B,H and the anchor work for every word in that wheel. The anchor is odd and 13 mod 15 for a start in state A.

For a finite word of n blocks, include every q≤8n+1 in that wheel. There are 8n+1 prime candidates including intermediate marks, so larger primes cannot have every residue covered. The full tuple is admissible. To force consecutivity, choose one new distinct guard prime greater than the span for each skipped odd position, and force divisibility there by CRT. No guard then divides any marked position. For primes not dividing the resulting common difference of starts the original admissibility still applies. Dickson’s conjecture would give infinitely many starts realizing the specified word by actual consecutive primes. B,H may depend on the length. There is no unconditional prime example or fixed-band asymptotic claim.

In particular, rules on the two offsets alone, such as forbidding their direct switch or enforcing a small number of switches, do not follow from hot odd sixth cells plus any fixed finite wheel uniformly in B,H. This does not imply that the logarithmic-squared cap is optimal.

## Direct replay

```js
const states=[["200035",13,0],["000053",2,4]];
const box=[["20003500","20003520"],["00005300","00005320"]];
const P=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0];};
let low=Infinity;
for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 const w=box[a][b],s=w+states[b][0];
 if(w.slice(0,6)!==states[a][0])throw Error("state");
 let r=states[a][1],dev=states[a][2],step=0;
 for(let i=0;i<8;i++){
  const x=+w[i], h=15+(x>=3?43:0)+x%3;
  r=(r+2*h)%15;step+=2*h;dev+=2*((x>=3?-2:0)+x%3);
  if(r%3===0||r%5===0||![0,4].includes(dev))throw Error("wheel");
  const input=[...s.slice(i,i+7)].map(Number);
  const y=P(input.map(x=>(x>=3?43:0)+x%3)), y2=P(input.map(x=>(x>=3?73:0)+x%3));
  if(y<=10||y%2!==1||y2!==y+30)throw Error("hot parity");
  low=Math.min(low,y);
 }
 if(step!==420+states[b][2]-states[a][2]||r!==states[b][1]||dev!==states[b][2])throw Error("return");
}
if(low!==31)throw Error("minimum");
```
