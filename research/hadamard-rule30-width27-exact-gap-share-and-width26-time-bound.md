# Exact gap-count share survives through width 27

The [full width-25 subset graph](https://github.com/eliottcassidy2000/math/blob/f6e8c154fcf8f751aed76f56c4a3ea3ccf2adeb3/research/hadamard-rule30-width25-exact-both-rates-and-critical-cycles.md) bounds the fraction of gaps of length three by 3/16, and gives two maximizing cycles. The cycle `4113411342441413` really lifts to width **27**, so the same exact gap-count share holds at widths **26 and 27**. This is a free-exterior alternating-center strip result, not a singleton orbit claim.

Width-27 start is 102729287, exterior period is 114 physical ticks, and three of the 16 gaps have length three, with 57 elapsed zero-phase sample intervals. Here is its entire one-period exterior:
    
    010100001000000000000100000000001000000000100000000000000000000000000000100000100001001000100000000000010000000000

The following direct check needs no upper-width graph:
```js
const w=27,M=2**w-1,H=2**(w-1),word="4113411342441413",b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
const tape="010100001000000000000100000000001000000000100000000000000000000000000000100000100001001000100000000000010000000000";
const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
let s=102729287; if(tape.length!==114||b.length!==57||[...word].filter(x=>x==="3").length!==3)throw Error("shape");
for(let j=0;j<b.length;j++){if((s&1)!==b[j])throw Error("mark");s=F(F(s,0,+tape[2*j]),1,+tape[2*j+1]);}
if(s!==102729287)throw Error("return");
```

## The different elapsed-time question

Combine the full width-25 graph with two certified exclusions:
- [width-26 79-sample cut](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md) `1341113414111341134111341`;
- [width-24 79-sample cut](https://github.com/eliottcassidy2000/math/blob/e510a846c3a31c421924320485495d7bde5d8e83/research/rule30-width26-equality-walk-79-sample-width24-cut.md) `1113411341113414111341413`.

The product has 23,619 states and 41,582 edges. It gives **35K−2L≤189**, so elapsed share is at most **8/35** from width 26 onward. Reproduce by applying the referenced suffix-tracker twice to the full width-25 graph, then running the linked integer audit as `audit(E,2,35,1)`: maximum 189 and tight recurrent graph 33 edges. Its only simple elapsed maximizer, `411341113414111341113414111341413`, is not a lift. In the stable width-25 projection bank (2,770 states), lift both outer bits: at width 26 this already goes empty on sample 36 of the first period. So the 8/35 bound is not claimed sharp for width 26, and does not exclude the aperiodic sampled tail needed by the single seed.
