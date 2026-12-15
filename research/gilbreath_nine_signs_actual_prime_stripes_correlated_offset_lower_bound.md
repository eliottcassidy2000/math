# Four actual prime packets force the three-anchor XOR repair

The [nine-name correlated-offset example](https://github.com/eliottcassidy2000/math/blob/b6d76f29561275664afb11b4e525776f09259ed1/research/heraclitus_native_newton_correlated_offset_faults_20261215.md#same-fault-groups-different-verdict-xor-and-all-equal-words) shows a synthetic XOR verdict can lose an entire offset while a histogram would detect it. In fact the XOR obstruction **is realized on actual consecutive primes**, with the same supplied raw residue word in the good and bad inputs.

Use m=9 active first-fold cells, so each packet is 11 consecutive primes. The common raw prime residue word modulo three is

    21212122122.

Let y_i be 1 when the absolute first half-gap difference at position i is 1 mod 3; let it be 0 when it is 2. None is divisible by 3 in these packets. Use masks Σ y_i 2^i and positions 0…8. The four packets have:

| First prime | Last prime | y mask | Difference from the good mask |
|---:|---:|---:|---|
| 128951 | 129023 | 511 | none |
| 226799 | 226913 | 438 | {0,3,6} |
| 1128143 | 1128287 | 365 | {1,4,7} |
| 2226569 | 2226713 | 219 | {2,5,8} |

The good mask certifies that all eight contained second-fold cells are multiples of three. The other masks do not. In the cyclic sign-index observer with offsets 1,2,3,4, each bad word differs from the good word on all three domains of offsets 1,2,4, but agrees on offset 3. One offset domain can corrupt or erase all its pair bits together. An anchored name separates a stripe only when it is in that stripe. Thus reaching grouped distance four here **requires a separate named singleton in each residue class modulo three**, even when the candidates are restricted to genuine consecutive prime packets. Three such anchors suffice by the general divisor test; this is an exact arithmetic lower witness for this finite observer, not a bound on the prime-2 wall.

The cyclic comparisons wrap the nine sign indices only for the observer. No prime gap wraps around a packet.

## Replay

```js
const mk=(p,q)=>{
 const P=[];for(let n=p;n<=q;n+=2){let prime=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){prime=false;break;}if(prime)P.push(n);}
 if(P.length!==11||P[0]!==p||P.at(-1)!==q||P.map(x=>x%3).join('')!=='21212122122')throw Error('packet');
 let v=0;for(let i=0;i<9;i++){const d=Math.abs(P[i]+P[i+2]-2*P[i+1])/2;
 if(d%3===0)throw Error('inactive');
 if(d%3===1)v|=1<<i;}
 return v;
};
const B=[[128951,129023,511],[226799,226913,438],[1128143,1128287,365],[2226569,2226713,219]];
const edge=(m,i,j)=>((m>>i)^(m>>((i+j)%9)))&1;
for(const [p,q,m] of B){
 if(mk(p,q)!==m)throw Error('mask');
 if(m!==511&&![1,2,3,4].every(j=>Array.from({length:9},(_,i)=>edge(m,i,j)).some(Boolean)===(j!==3)))throw Error('offset');
}
```
