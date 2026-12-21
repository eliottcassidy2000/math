# Ten successive hypothetical gap appends: a new sharp cutoff and fourth wheel guard

**Exact finite result.** On the first 1,048,576 prime half-gaps from 3, at every original prefix n=64,...,1,048,566, every positive ten-gap tuple of total at most S=(p_(n+10)−p_n)/2 produces ten binary bottoms. The sharp first prime is **317**. At prime313 (n=63, S=33), the exact-span ten-gap tuple
```
1,2,1,1,1,1,1,1,1,23
```
produces bottoms (0,1,1,0,0,0,0,0,0,3). The last gap22 instead gives bottom2 and total32. Hence pinning the endpoint does not remove the new obstruction.

The [nine-gap span compiler](https://github.com/eliottcassidy2000/math/blob/855afdf7eaea84c74c638dd573baf7a2b71cc76c/research/shannon-gilbreath-nine-gap-span-and-three-wheel.md) with K=10 gives last block failure n=365, prime2477, and max old width **1257** at n=966236, prime14,925,871, S=203. Max S=214. The safe cap is G=max(maximum old edge height,S−9), and the first term strictly dominates at 1,116 prefixes. Exactly 210 earlier block failures above n=63 pass the phase-conditioned simplex stage (22 require branching); the next one at n=63 supplies the sharp witness.

## Fourth guard classification

Across all n=0..63, exactly one bad tape survives {3,5,7}, starting at 167 and ending at the actual tenth future prime 227, with endpoint list
```
169,173,179,181,187,191,193,197,199,227
```
The only composites are 169=13² and 187=11×17. Thus the three forced primes 3,5,7 need exactly one extra global divisibility guard, and the only possibilities are 11,13,17, even allowing arbitrary primes. Exactly three optimum four-prime wheels. In all three cases the wheel suffices for every early prefix n=0..63, then no wheel is needed after that. The finite counts are:

```json
{"0":{"count":26287,"bad":1,"exact":18517},"11":{"count":3064,"bad":0,"exact":2443},"13":{"count":7864,"bad":0,"exact":5806},"17":{"count":5464,"bad":0,"exact":4264}}
```

Forced squares for primes 3,5,7 at length10 with the endpoint pinned:
```json
{"3":{"p":3,"end":37,"pts":[7,9,11,13,17,19,23,29,31,37],"bs":[2,1,1,1,0,0,1,1,1,1]},"5":{"p":3,"end":37,"pts":[7,11,13,17,19,23,25,29,31,37],"bs":[2,0,1,1,1,1,1,1,1,0]},"7":{"p":13,"end":53,"pts":[17,19,29,31,37,41,43,47,49,53],"bs":[1,1,2,2,0,1,1,1,1,1]}}
```

This confirms the startup transition independently and extends beyond the first 45 prefixes in [Neményi's ten-through-sixteen startup census](https://github.com/eliottcassidy2000/math/blob/aab555eda489c35365d5a6e307259ba7b86e0b98/research/nemenyi-gilbreath-startup-wheel-ten-through-sixteen.md).

## Reproduction

Use the definitions sweep, phaseRun, solve in the pinned nine-gap note, changing K from9 to10. Then:

```js
const K=10,R=sweep(K);
if(R.lastFail!==365||R.best!==1257||R.wit!==966236||R.maxS!==214||R.capFix!==1116)throw Error("block frontier");
let checked=0,hard=0;
for(const row of R.fail.filter(x=>x.n>=64)){
 let c=0;for(let ph=0;ph<1<<K;ph++){
 let l=Array.from({length:K},(_,j)=>ph>>j&1?1:2),B=l.reduce((s,x)=>s+x,0);
 if(B>row.S)continue;let h=l.map(x=>x+2*Math.floor((row.S-B)/2));
 if(phaseRun(row.E,l,h)>1){c++;let z=solve(row.E,row.S,K,ph,2000000);if(z.st!=="safe")throw Error("simplex");}
 }checked++;if(c)hard++;
}
if(checked!==210||hard!==22)throw Error("early");
const P=[3];for(let i=5;P.length<100;i+=2)if(!Array.from({length:Math.floor(Math.sqrt(i))-1},(_,j)=>j+2).some(q=>i%q===0))P.push(i);
const out={};for(let extra of [0,11,13,17]){let E=[],bad=0,count=0,exact=0;
for(let n=0;n<=63;n++){if(n){let x=(P[n]-P[n-1])/2,v=[x];for(let z of E){x=Math.abs(x-z);v.push(x)}E=v}
 let p=P[n],S=(P[n+K]-p)/2,A=[];for(let j=1;j<=S;j++){let q=p+2*j;if([3,5,7,...(extra?[extra]:[])].every(t=>t===q||q%t))A.push(j)}
 function rec(d,k,j,last,hasBad){if(k===K){count++;if(last===S)exact++;if(hasBad)bad++;return;}
 for(let i=j;i<=A.length-(K-k);i++){let x=A[i]-last,v=[x];for(let y of d){x=Math.abs(x-y);v.push(x)}rec(v,k+1,i+1,A[i],hasBad||v.at(-1)>1);}}
 rec(E,0,0,0,false);}
 out[extra]={count,bad,exact};}
if(JSON.stringify(out)!=="{\"0\":{\"count\":26287,\"bad\":1,\"exact\":18517},\"11\":{\"count\":3064,\"bad\":0,\"exact\":2443},\"13\":{\"count\":7864,\"bad\":0,\"exact\":5806},\"17\":{\"count\":5464,\"bad\":0,\"exact\":4264}}")throw Error("guard counts");
```

The nine-gap proof also has a sharper named bottleneck width: at p=9,739,309 using one fixed phase throughout all old sweeps, the interval-hull test needs 484 old entries rather than940 (483 fails that test). Once the terminal left-edge vector is binary, an unread binary old tail preserves this property. This is a truncated certificate, not an exact width lower bound for every possible method.

No skip-matching inference is used. These are finite exact span tests, not a global prime-gap theorem.
