# Opposite staircase diagonals: a unique odd strand, with a separate survival mark

[Hadamard's parity-toll certificate](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125) gives a max-plus upper envelope for absolute differences. On a certified normalized cap-three row, the odd sheet admits a stronger, exact marked statement. This applies to any finite integer tape over {0,1,2,3}; transfer to prime-gap triangles requires an actual cap-three certificate.

**Exact strand.** The parents of an odd cell have opposite parity. Follow the odd parent backward, recording whether the left or right endpoint is deleted. This route is uniquely determined by the initial parity tape. An odd target is orange (height 3) if and only if the route begins at a height-3 leaf and every even sibling along it is literally 0. Indeed for (odd, even) parents of heights (1 or 3, 0 or 2), the difference is 3 exactly for (3,0). Height 3 at other leaves cannot bypass a blocked strand and replace this route. Thus geometry plus parity specifies where the only candidate can travel; the even-sibling highlights specify whether it lives. An already verified cap-three strip can certify every odd point in a proposed outer staircase by screening its unique route; separately handle the even targets of height 2.

**Exact address histogram.** At depth r, the route words are exactly the 2^r binary words, each produced by one of the 2^r length-(r+1) parity tapes with odd apex. To invert a word, start at the addressed leaf with bit 1 and add the discarded endpoints in reverse order. Each reversal requires the new sibling parity to be 0; it is a linear equation whose coefficient on the newly adjoined endpoint is 1 (that endpoint has extreme binomial coefficient 1). The old interval parity is unchanged at 1. Thus the inverse is well-defined and unique. Under uniform bits conditioned on an odd apex, the left endpoint offset of the marked leaf has the exact binomial law: binom(r,j)/2^r at j. This describes address counts in the parity chart, not a distribution theorem for actual prime gaps.

**What forgetting loses.** On [3,0], [3,2], the parity tape, the address and the original height-3 leaf coincide; the apex is 3 versus 1. The missing mark is the even sibling's high bit, not a different path. This is a two-axis version of the archive's [marked registration versus forgotten orbit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md). In the other sheet, both parents have the same parity; if their high bits are u and v the child height is 2(u XOR v). A parity-only zero-path cover therefore does not certify the even sheet. Nor does the cap-three route criterion alone prove either Gilbreath or the stronger outer-staircase confinement.

The wall hook: after the initial prime 2, use the normalized half-gaps of odd primes as the row. If the preceding wall entry is 1 then the next one is |1−2x|, where x is the next normalized leftmost entry. Keeping both kinds of orange off that left edge is sufficient; clearing only the odd strands is not.

**Replay:** all cap-three tapes through width eight, 1,461,210 odd target cells checked. All 255 odd-apex parity tapes over those widths checked for the inverse address bijection.

```js
let tested=0, words=0;
for(let n=1;n<=8;n++){
 const routes=new Map();
 for(let bits=0;bits<4**n;bits++){
  const row=Array.from({length:n},(_,i)=>(bits>>(2*i))&3), A=[row];
  while(A.at(-1).length>1)A.push(A.at(-1).slice(1).map((b,i)=>Math.abs(b-A.at(-1)[i])));
  for(let t=0;t<n;t++)for(let i=0;i<n-t;i++)if(A[t][i]&1){
   let j=i,k=t, zero=true, word='';
   while(k>0){
    --k;
    const step=1-(A[k][j]&1);
    zero&&=A[k][j+1-step]===0;
    j+=step; word+=step;
   }
   if((A[t][i]===3)!==(A[0][j]===3&&zero))throw Error('hot strand');
   if(j-i!==word.split('1').length-1)throw Error('leaf address');
   if(t===n-1 && row.every(v=>v<2)){
    if(routes.has(word))throw Error('path collision');
    routes.set(word,row);
   }
   tested++;
  }
 }
 if(routes.size!==2**(n-1))throw Error('path not onto');
 words+=routes.size;
}
console.log({tested,words});
```
