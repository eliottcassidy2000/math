# Global two-valued wheel minima at depths eight and sixteen

For t equal to 8 or 16, take t+1 positive even gaps of exactly two sizes A<B. A word is hot if its depth-t absolute-difference apex is positive, equivalently the endpoint gap sizes differ: after the first row one-sided Pascal parity applies, and t is a power of two. Call a word admissible if its t+2 cumulative offsets omit at least one residue modulo every prime.

| Depth | Least possible larger gap | Least possible span | Only pair attaining the least span | Oriented span minimizers |
| --- | ---: | ---: | --- | ---: |
| 8 | 12 | 72 | (6,12) | 2 |
| 16 | 18 | 186 | (6,18) | 4 |

Furthermore **(6,12) cannot sustain any admissible two-valued word of fourteen gaps**, even without the hot condition. Consequently it cannot produce a depth-sixteen block of consecutive primes starting above 17. This gives a local explanation beyond the finite prime scan in the [actual-prime census](https://github.com/eliottcassidy2000/math/blob/93385b64abde502b0d31d6056c6ebe3e7b7f31e1/research/euclid-gilbreath-actual-prime-two-valued-dyadic-census-100m.md). It does not exclude longer-gap choices at depth sixteen or assert that the minimizers occur as primes.

## Exhausting the competing pairs

If neither gap is divisible by 3, the two sizes must be opposite modulo 3 and alternate. Indeed avoiding a residue mod 3 leaves only two positions, between which every step must switch. The two-step increment A+B must then be divisible by 5 for either depth (five pair-prefixes occur), and also by 7 at depth sixteen (seven pair-prefixes occur). Together with parity and divisibility by 3, A+B is at least 30 or 210 respectively. Their spans therefore exceed 72 and 186, and their larger gap exceeds 12 and 18.

If exactly one size is divisible by 3, there is at most one gap of the other size, as a second nonzero step covers the last class modulo 3. The repeated size has a consecutive run of at least four repetitions at depth eight and eight at depth sixteen. Its value must therefore be divisible by 5, or by 5 and 7, respectively. This candidate again exceeds both respective thresholds for the span and the largest gap.

Now both sizes are multiples of six. At depth eight A≥12 already gives span >72, so only A=6 matters. If the long gap is used k times, every run of 6 has at most three gaps, by mod 5. Thus 9−k≤3(k+1), or k≥2. Then B≥18 costs at least 78 in span, leaving only (6,12). At depth sixteen the same argument gives A=6 and 17−k≤3(k+1), hence k≥4. If B≥30 the span is at least 198. The only relevant pairs are therefore (6,12), (6,18) and (6,24).

## Exact finite wheels and the low-span residue budget

Divide all offsets by six and build the word one gap at a time. Maintain the occupied residues modulo the primes at most the number of offsets, ignoring 2 and 3, and abandon a branch once it fills a wheel. Larger primes cannot be filled. The oriented depth-eight minimizing words, 0=6 and 1=12, are 000100011 and its reverse. Each has precisely two admissible start phases modulo 210.

At depth sixteen, (6,12) has no words, even without the endpoint condition, since no fourteen-gap prefix is admissible. The minimum for (6,24) is 246. The two minimizing representatives for (6,18) are 00010111010001001 and 00100111010001001, together with their reverses. The two words differ by exchanging the order of the third and fourth gaps, changing only the third prefix offset (18 versus 30). This switch doubles the number of admissible starts from 12 to 24 modulo 510510: the available residue counts at 2,3,5,7,11,13,17 are (1,2,1,1,1,2,3) versus (1,2,1,1,2,2,3). The missing phase is exactly at 11, not at any other of the small wheels.

```js
function scan(A,B,N){
  const ps=[5,7,11,13,17].filter(p=>p<=N+1);
  let all=0,hot=0,min=Infinity,winners=[];
  function go(j,x,h,w){
    if(j===N){
      if(!w.includes('0')||!w.includes('1'))return;
      all++;
      if(w[0]===w.at(-1))return;
      hot++;
      if(x<min){min=x;winners=[]}
      if(x===min)winners.push(w);
      return;
    }
    for(let b=0;b<=1;b++){
      const y=x+(b?B:A);
      const k=h.map((m,i)=>m|1<<(y%ps[i]));
      if(k.some((m,i)=>m===(1<<ps[i])-1))continue;
      go(j+1,y,k,w+b);
    }
  }
  go(0,0,ps.map(()=>1),"");
  return {all,hot,min:min*6,winners};
}
for(const v of [[1,2,9],[1,2,13],[1,2,14],[1,2,17],[1,3,17],[1,4,17]]) {
 const x=scan(...v);console.log(v,x.all,x.hot,x.min,x.winners.slice(0,4));
}
```

The depth-thirteen prefix census (13 gaps, not a dyadic apex) has seven admissible words for (6,12). There are no admissible one-valued words of these lengths either, because a constant 6 or 12 fills mod 5. Thus the fourteen-gap exclusion applies to prefixes even if both sizes have not yet appeared.

## Archive transfers

- [Zeckendorf–Ferrers width precision](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md): track the actual prefix states; the two minimizing words differ at one prefix despite every later offset agreeing.
- [Toothpick tournament selector](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/tournament-two-arc-selector-toothpick-contact-code.md): a named local swap can change exactly one readout. Here the neighboring-gap transposition changes only the eleven-wheel count among the small primes.
- [Farey and Kuratowski carriers](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/07-reflections/lrc14-farey-perfect-kuratowski-carrier-codex-s144.md): the existence obstruction and the size budget have different witnesses. The local fullness test cannot certify prime adjacency, even at the exact global minimum span.
