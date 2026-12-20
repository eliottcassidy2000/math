# Cap-six height four on consecutive primes through 100 million

The [mod-15 cooling theorem](https://github.com/eliottcassidy2000/math/blob/196765339d74eacf4507e876af4ad38078d6b731/research/littlewood-gilbreath-cap-six-extreme-cooling-mod-fifteen.md) makes a surviving 4 use exclusively zero siblings above depth 3. This census asks which such paths actually occur. Scan every block of consecutive primes strictly above 5, with both endpoints at most 100,000,000 and every gap at most 12. Use half-gaps as depth zero. The counts of apex 4 at depths 1 through 8 are respectively

    199800  29504  9744  2131  395  116  31  8

There are none at larger depths within this cutoff. The eight deepest blocks are below. The direction word reads backward from the apex to the marked depth-three 4; L/R identify the higher parent. The other parent is 0 in all five steps.

| First prime | Last prime | Half-gaps | Backtrace |
|---:|---:|:---:|:---:|
|266663|266719|432121654|RLLRR|
|2674513|2674561|234321216|RRRRR|
|2846741|2846801|456123432|LRRLL|
|3058849|3058903|561212343|RLLLL|
|3058859|3058907|612123432|LLLLL|
|25388323|25388381|323432165|LRRRR|
|35851327|35851399|654321654|RLLRR|
|43713557|43713611|123432165|LRRRR|

The same census was obtained by streaming right-edge updates and direct triangle recomputation. The extreme path can stay straight or reverse twice, so after depth three the zero-sibling restriction does not force a single orientation or even a single turn. The eight witnesses are not an all-height classification or an upper bound beyond the cutoff.

## Streaming replay

The cap resets the right edge whenever one gap exceeds 12. After adding a new half-gap the reversed right edge stores the apices of all suffix lengths ending there: use the old right edge as the other parent at each depth. A block of n half-gaps has depth n-1.

```js
const N=100000000,b=new Uint8Array(N/2+1);
for(let p=3;p*p<=N;p+=2) if(!b[p>>1])
  for(let j=p*p;j<=N;j+=2*p)b[j>>1]=1;
let last=0,edge=[],count=[];
for(let p=7;p<=N;p+=2) {
  if(b[p>>1])continue;
  const g=(p-last)/2;
  if(last&&g<=6){
    let t=g,next=[g];
    for(let j=0;j<edge.length;j++){
      t=Math.abs(t-edge[j]);next.push(t);
      if(t===4)count[j+1]=(count[j+1]||0)+1;
    }
    edge=next;
  }else edge=[];
  last=p;
}
console.log(count);
```
