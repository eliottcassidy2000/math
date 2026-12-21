# Bit length and low digits beat either end alone on the three-party collar

[Erdős's leading-bit readout](https://github.com/eliottcassidy2000/math/blob/094c75db78db7037afa24dab58cfe25607591203/research/erdos-chan-pak-four-party-leading-bits-histogram.md) for the four-party gate suggests lending the bit length to both ends, not to the leading end only. For the three-party bare strong collar, let H be the reported Hamilton count, L its binary length. Charge u+v for reading u leading and v trailing digits, with L public in every comparison in the table. Treat the ends literally (no hidden promise on the middle). The histogram ranges over all five local count pairs in the [three-party readout](https://github.com/eliottcassidy2000/math/commit/2f29c53764a45bc435e03a66b16225aae649fda0).

| gates | histograms | minimum u+v for histogram | one optimum (u,v) | minimum u+v for overlap only |
|---:|---:|---:|---:|---:|
| 4 | 70 | 10 | (0,10) | 8 |
| 8 | 495 | 11 | (0,11) | 11 |
| 16 | 4,845 | 15 | (0,15) | 15 |
| 20 | 10,626 | 17 | (8,9) | 17 |
| 26 | 27,405 | 17 | (0,17) | 17 |
| 32 | 58,905 | 17 | (0,17) | 17 |

At 32 gates, **the unique optimum is (0,17)**, with the full count reaching 274 bits. Length plus leading bits alone needs 18, while trailing bits without length need 25. At 20 gates all three optimal splits are (0,17),(8,9),(17,0). At four gates, 8 trailing bits plus length recover the overlap but not the histogram. Precision, exact count communication, and the cost to compute the count are distinct. This is a finite census, not an asymptotic estimate for the optimal split. The bit length is side information, not a claim that it is free to obtain from a protocol.

For each split the integer recorder is the triple (L, H shifted down to u bits, H mod 2^v). Sort or hash by that triple. Full histogram recovery means no collisions; overlap recovery allows a collision exactly when the two histograms have the same number of 23-type gates. Exhausting all u for a total t and all t up to the first success proves optimality. The replay below is independent of the earlier leading and trailing censuses.

```js
function mixed(m){const A=[17n,23n,29n,33n,37n],F=[224n,272n,320n,360n,376n],P=B=>B.map(b=>Array.from({length:m+1},(_,i)=>b**BigInt(i))),p=P(A),q=P(F),V=[];
for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++)for(let c=0;c<=m-a-b;c++)for(let d=0;d<=m-a-b-c;d++){const e=m-a-b-c-d,H=p[0][a]*p[1][b]*p[2][c]*p[3][d]*p[4][e]+q[0][a]*q[1][b]*q[2][c]*q[3][d]*q[4][e];V.push({H,b,n:H.toString(2).length,v:[a,b,c,d,e]})}
let tests=[];for(let t=0;t<=3*m+10;t++){let exact=[],count=[];for(let u=0;u<=t;u++){const v=t-u;let S=new Map,same=false,wrong=false;const mask=(1n<<BigInt(v))-1n;for(const o of V){const key=`${o.n}:${o.H>>BigInt(Math.max(o.n-u,0))}:${o.H&mask}`;if(S.has(key)){same=true;if(S.get(key)!==o.b){wrong=true;break}}else S.set(key,o.b)}
if(!same)exact.push([u,v]);if(!wrong)count.push([u,v]);}
tests.push({t,exact,count});if(exact.length)break;
}return [m,V.length,tests.find(t=>t.exact.length),tests.find(t=>t.count.length)]}
console.log([4,8,16,20,26,32].map(mixed));
```
