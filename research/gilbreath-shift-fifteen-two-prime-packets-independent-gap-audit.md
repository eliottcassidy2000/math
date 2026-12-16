# Independent composite-gap audit for the two shift-15 packets

This audits both starts posted in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797412081736149). The prescribed odd half-offsets are 0,15,32,54,77,92,125,140,155,170. For both starts, **every intervening non-endpoint is composite**, witnessed by an explicit proper divisor. Odd offsets through 170 are tried first against primes through 10,000, with the remaining 15 divisors listed below; even integers are trivial. This is independent of how the starts were found.

| Prime cutoff | Odd interior positions covered, first start | Second start |
|---:|---:|---:|
| 59 | 140 | 141 |
| 73 | 140 | 149 |
| 89 | 141 | 149 |
| 109 | 141 | 150 |
| 10000 | 152 | 155 |

There are 161 required odd interior positions. In particular, a full cap-109 CRT cover is *not* necessary on an actual consecutive-prime example: the prefixes leave **20** and **11** interior sites respectively to composite factors larger than 109. This is a statement about these two starts, not about minimality of a full cover or optimal search ordering. It isolates the composite side of the claimed packets; the endpoint primality certificates remain separate.

```js
const S=[207141751127280797787280273n,4690920479267065071310809151385713n];
const H=[0,15,32,54,77,92,125,140,155,170], F=[[0,23,"149489"],[0,27,"129959"],[0,33,"17273801887"],[0,72,"171511633789"],[0,93,"14219654143"],[0,104,"393163271"],[0,114,"9082312764293"],[0,117,"13759"],[0,119,"11839"],[1,23,"60139"],[1,30,"17657"],[1,48,"690997"],[1,69,"63771129317939"],[1,114,"2929870561"],[1,132,"395509"]];
const P=[];for(let p=2;p<=10000;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
for(let i=0;i<2;i++){
 const A=[];for(let h=1;h<170;h++)if(!H.includes(h)){
   const n=S[i]+2n*BigInt(h);
   const p=P.find(p=>n%BigInt(p)===0n);
   const d=BigInt(p??F.find(([j,k])=>j===i&&k===h)[2]);
   if(d<=1n||d>=n||n%d)throw Error("composite gap");
   A.push(d);
 }
 if(A.length!==161)throw Error("offset count");
 const T=[59,73,89,109,10000].map(t=>A.filter(d=>d<=BigInt(t)).length);
 if(T.join()!==["140,140,141,141,152","141,149,149,150,155"][i])throw Error("cap tariff");
}
```
