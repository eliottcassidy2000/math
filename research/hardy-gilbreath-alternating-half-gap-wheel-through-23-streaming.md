# Alternating half-gap parity through the 23-wheel, in streaming space

For any increasing sequence of primes above 23 with 2n alternating half-gap parity bits and span S, regardless of consecutiveness,
```
10771069 S >= 223092870 n - 168562347636.
```
The slope and additive loss are sharp for the wheel, not claimed sharp for primes. The sharp finite wheel witness starts at 186820171, takes 3503295 pairs, and spans 72545406. The recurrent trace uses 21542138 pairs per turn of length 446185740.

This extends [the through-19 synchronizing matcher](https://github.com/eliottcassidy2000/math/blob/1a4aa441968630e195d5992729a6fff09c4a849b/research/gilbreath-alternating-gap-bits-synchronizing-wheel-through-19.md). Write x=2j+1, so the retained index has period P=23# when its parity is retained (the original x period is 2P). Greedy earliest matching works for fixed start and target tape by induction. The 0011 reset described there exists wholly inside a wheel turn: its four sites occupy a span of only ten, and the CRT constraints yield many starting points per turn. Only starts within ten of the end could cross the cut. After the first post-start reset the greedy phase is recurrent, and one full turn adds exactly L pairs, making its score M*n-N*S zero over each such period at M/N=2P/L. Thus to maximize the score one need only start in turn one and end within three turns. A window that stretches farther can delete a whole recurrent turn while preserving the matched phase, translating its later suffix backwards by the wheel period. For the opposite initial gap parity, reverse and negate.

Unlike storing a successor and potential for every retained site, keep only four current registers. Two hold the best value of 2N*j_start+M*n after a complete pair or an empty start, indexed by parity of the last site. The other two hold the corresponding best value after consuming the first gap of the next pair. Visiting parity c uses the opposite complete register to create a half pair and the same half register to complete a pair, using the old half value so no site is used twice. A delayed choice is included by maximizing with the previous register; by earliest matching it cannot make the exact maximum exceed the greedy one. The point of the streaming recurrence is that no global index table for the expanded wheel is needed.

## JavaScript replay

```js
let W=9699690,R=[];
for(let i=0;i<W;i++){
 let x=2*i+1;
 if(x%3&&x%5&&x%7&&x%11&&x%13&&x%17&&x%19)R.push(i);
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function run(p){
 let P=p*W,phase=0,hits=0;
 for(let t=0;t<2*p;t++)for(const i of R){
  let j=t*W+i;
  if(p>1&&(2*j+1)%p===0)continue;
  if((j&1)===(phase>>1)){phase=(phase+1)&3;if(t>=p)hits++;}
 }
 let L=hits/2,g=gcd(2*P,L),M=2*P/g,N=L/g;
 // All score arithmetic is even, so exact within [-2^54,2^54].
 if(M%2||6*N*P>=2**54)throw Error("use BigInt");
 let f=[-Infinity,-Infinity],h=[-Infinity,-Infinity];
 let fs=[0,0],hs=[0,0],best=[0,0,0];
 for(let t=0;t<3*p;t++)for(const i of R){
  let j=t*W+i;
  if(p>1&&(2*j+1)%p===0)continue;
  let c=j&1,o=1-c,b=h[c]+M,s=hs[c];
  if(b>=2**54)throw Error("use BigInt");
  if(f[o]>h[c]){h[c]=f[o];hs[c]=fs[o];}
  let d=b-2*N*j;
  if(d>best[0])best=[d,s,j];
  if(t<p&&2*N*j>b){b=2*N*j;s=j;}
  if(b>f[c]){f[c]=b;fs[c]=s;}
 }
 return {p,L,M,N,loss:best[0],start:2*best[1]+1,
   span:2*(best[2]-best[1]),pairs:(best[0]+2*N*(best[2]-best[1]))/M};
}
console.log(run(1),run(23));
```

The control run reproduces the through-19 slope, additive constant, and attaining witness. Periodic parity control still does not transfer to actual prime occurrence, full absolute differences, or the Hardy–Littlewood twin deficit.
