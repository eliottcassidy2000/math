# Each second-carry slot switches independently on actual prime windows

Extend [Neményi's depth-seven second-carry pair](https://github.com/eliottcassidy2000/math/blob/484bd3a93cf8a0a6d88a2eb9fbe3fdcda7747e0d/research/nemenyi-gilbreath-second-carry-prime-witness-mod-sixteen.md) by requiring exactly one designated parity in the valuation-two register to change. **All three choices occur**, with the same span, every prime residue mod 16, linear term mod 16, and the separately upgraded lower sums mod 8 and mod 4 in each pair. A sieve of all full nine-prime windows through 50,000,000 gives the following exact finite minima. The minimum span for any second-layer flip (not necessarily a single slot) is also **68** in that scan.

| fold slot (depth, offset), zero-based | span | two starts | apices |
|---|---:|---|---|
| (0,3) | 68 | 32243789, 35685149 | 0, 8 |
| (2,1) | 76 | 21777013, 39585397 | 8, 0 |
| (2,3) | 76 | 8840401, 23348401 | 0, 8 |

## Prime and carry certificates

Each displayed full interval was independently checked by trial division of every odd integer through its square root. The three fold values below are in order (0,3),(2,1),(2,3); only the highlighted slot parity changes in its designated pair. L and S_v have the signed conventions of the linked proof, with apex L+2S_0+4S_1+8S_2.

- Primes: 32243789, 32243791, 32243797, 32243801, 32243819, 32243831, 32243837, 32243843, 32243857. L=132, (S_0,S_1,S_2)=(26,-12,-17); fold values (3,2,0).
- Primes: 35685149, 35685151, 35685157, 35685161, 35685163, 35685191, 35685197, 35685203, 35685217. L=-428, (S_0,S_1,S_2)=(146,36,0); fold values (0,0,0).

- Primes: 21777013, 21777023, 21777031, 21777037, 21777043, 21777073, 21777079, 21777083, 21777089. L=-408, (S_0,S_1,S_2)=(148,30,0); fold values (0,0,0).
- Primes: 39585397, 39585407, 39585431, 39585437, 39585443, 39585457, 39585463, 39585467, 39585473. L=-72, (S_0,S_1,S_2)=(92,-18,-5); fold values (0,5,0).

- Primes: 8840401, 8840407, 8840411, 8840417, 8840431, 8840437, 8840443, 8840467, 8840477. L=72, (S_0,S_1,S_2)=(16,20,-23); fold values (4,3,0).
- Primes: 23348401, 23348407, 23348411, 23348417, 23348447, 23348453, 23348459, 23348467, 23348477. L=408, (S_0,S_1,S_2)=(8,60,-82); fold values (12,11,11).

The three constructions isolate the slots separately with **different** lower-ledger keys. This does not exhibit a common lower-ledger fiber with all eight masks, nor prove a global minimum outside the sieve range. All windows are interior, not anchored at 2.

## Exact scan

The search enumerates 3,001,125 full odd-prime windows before span pruning. The residue word alone is packed in base 16 (nine digits, exactly representable); the remaining fields are decimal strings with separators, not appended to a floating-point integer. Maintain the first occurrence of each of the eight masks per key. A key includes span, so reducing a span cap never removes a potentially better pair. Initial caps 96 exclude no smaller candidate and all three eventual witnesses are below them.

```javascript
const scan = N=>{const comp=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!comp[p>>1])for(let j=p*p;j<=N;j+=2*p)comp[j>>1]=1;const ps=new Int32Array(N/8|0);let n=0;for(let j=3;j<=N;j+=2)if(!comp[j>>1])ps[n++]=j;const bin=[[1]];for(let m=1;m<=7;m++)bin.push(Array.from({length:m+1},(_,i)=>(bin[m-1][i]||0)+(bin[m-1][i-1]||0)));const table=new Map();let best=96,hit=null,min=[96,96,96],witness=[null,null,null],records=[];for(let k=0;k<n-8;k++){let span=ps[k+8]-ps[k];if(span>Math.max(...min,best))continue;let a=Array.from({length:8},(_,i)=>(ps[k+i+1]-ps[k+i])/2);let L=a.reduce((s,x,i)=>s+((-1)**(7-i))*bin[7][i]*x,0),S=[0,0,0],mask=0,b=0;
for(let t=0;t<7;t++){let m=6-t;let next=[];for(let i=0;i<=m;i++){let d=a[i+1]-a[i],c=bin[m][i],v=0;while(!(c&1))v++,c>>=1;let f=Math.max(0,-d);S[v]+=((-1)**(m-i))*c*f;if(v===2){mask|=(f&1)<<b;b++}next.push(Math.abs(d))}a=next}
let key=0;for(let i=0;i<9;i++)key=16*key+(ps[k+i]&15);key=key+':'+span+':'+(L&15)+':'+(S[0]&7)+':'+(S[1]&3);let o=table.get(key);if(!o){o=[-1,-1,-1,-1,-1,-1,-1,-1];table.set(key,o)}for(let m=0;m<8;m++){let h=o[m];if(h<0)continue;let d=m^mask;if(d===1||d===2||d===4){let t=Math.log2(d);if(span<=min[t]&&(!witness[t]||span<min[t])){min[t]=span;witness[t]=[...ps.slice(h,h+9),...ps.slice(k,k+9),m,mask]}}if((d^(d>>1)^(d>>2))&1){if(span<best||!hit){best=span;hit=[ps[h],ps[k],m,mask];records.push([span,...hit])}}}if(o[mask]<0)o[mask]=k;}return {N,n,best,hit,min,witness,records}};
console.log(JSON.stringify(scan(50000000)));
```
