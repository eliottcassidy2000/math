# Exact magnitude marks for the two first depth-161 cap breakers

The actual consecutive-prime cones ending at prime counts 5,418,139 and 5,418,143 have depth-161 heights 6 and 8, respectively. This is [Fermat's first-frontier pair](https://github.com/eliottcassidy2000/math/blob/aa0658523d0cab5ccf483a7c4583e9875e23c787/research/gilbreath-eight-million-prime-cap-handoff-and-first-failure.md), with [exact last faces and an endpoint-order observation](https://github.com/eliottcassidy2000/math/blob/c2469e9a70b25afb95d94de63ce0f9b876867a61/research/gilbreath-first-eight-million-frontier-overlapping-cones.md). The union of their depth-zero intervals is the 166 consecutive primes from 93,685,321 through 93,688,303.

## Mark price in a fixed local model

At checkpoint depth d, supply the actual ordinary parity of every divided height (raw heights modulo four) and supply the uniform upper bound H equal to the actual maximum across this joint row. All remaining heights are independently free in that residue and range. An exact coordinate certificate must force the left apex above 4 and the right above 6 on every compatible filling. It is not allowed to chase queries at later depths, correlate alternatives by assuming they come from primes, or re-use the actual next row as input.

| Depth | H | Joint heights from left to right | Exact minimum |
|---:|---:|---|---:|
| 156 | 20 | 6,8,8,6,8,20,18,18,20,0 | 10 |
| 157 | 20 | 2,0,2,2,12,2,0,2,20 | 9 |
| 158 | 18 | 2,2,0,10,10,2,2,18 | 8 |
| 159 | 16 | 0,2,10,0,8,0,16 | 6 |
| 160 | 16 | 2,8,10,8,8,16 | 4 |

The same minima hold if the two apex values must be exactly 6 and 8. From depths 156 through 158 every position belongs in the certificate: changing just that height to the fallback in the following row keeps all earlier supplied information and kills at least one breach. Dashes mean that position lies outside the two tested cones.

```
d=156     18, 0, 0, 2, 0, 0, 2, 2, 4, 4
d=157     10, 8, 6, 6, 0,14,16, 6, 8
d=158     10, 6, 4, 2,14,10, 6, 6
d=159      8, 6, 2, -,12,12, 4
d=160      6, 0, -, -,12, 4
```

At depths 159 and 160 the unneeded positions are between the two cones, not shared hidden magnitudes. At depth 158 the two cones still share their middle boundary cell. Its true value 10 cannot be hidden: the alternative 14 keeps its residue, retains the left apex 6, and drops the other apex to 4. This exhibits, on the same marked chart, a concrete failure of the suggestion that overlap supplies a free exact coordinate.

The type of read matters. At depth 159, once the four endpoint magnitudes are marked, the left middle is in {2,6,10,14} and the right middle in {0,4,8,12,16}. The left threshold test is the single veto “not 6”; the right exact-height test is the single veto “not 12”. For an exact pair, the left middle must be 2; the right can still be any value but 12. Thus rejecting a small middle band suffices; imposing a complete order chain is unnecessary. The coordinate-minimum claim is not a lower bound for general inequality or joint aggregate reads.

The [cached-zero stencil](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-sparse-contact-zero-branch-cache-recovery.md) works with one predictable linear footprint; a hot exact coordinate need not have that footprint here. The [prefix terminal-cut calculation](https://github.com/eliottcassidy2000/math/blob/37cdc759b86bf44c8981b80b75ff650bde096b84/research/weil_gilbreath_four_million_cap_six_noisy_handoff.md) gives a noisy price only after the cap, not for the two offending cones. [The shared hot-source trace](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md) exposes a third, distinct retention scheme: both separate certificates use the same large ancestral gap, but clipping that gap is not monotone. In a replay varying only the large gap, the synthetic alternatives 176, 178, 180, 182 give apex pairs (2,8), (6,12), (6,8), (10,8); these are not actual prime continuations.

## Replay

```js
const c=(function(){
const n=5418143,d=161,h=n-d-1,lim=100000000;
const sieve=new Uint8Array(lim/2+1);
for(let p=3;p*p<=lim;p+=2)if(!sieve[p>>1])for(let i=p*p;i<=lim;i+=2*p)sieve[i>>1]=1;
const pr=[];let k=1;
for(let p=3;p<=lim&&k<n;p+=2)if(!sieve[p>>1]){if(k>=h-4)pr.push(p);k++;}
if(pr.length!==166)throw Error([pr.length,k]);
const a=pr.slice(), rows=[a.slice()];
for(let j=1;j<=d;j++){for(let i=0;i<a.length-1;i++)a[i]=Math.abs(a[i+1]-a[i]);a.pop();rows.push(a.slice());}
return {h,primeEndpoints:[pr[0],pr[161],pr.at(-1)],pr,rows:rows.map((r,i)=>[i,r]).slice(146)};

})();
for(const [d,B] of c.rows.filter(([d])=>d>=156&&d<=160)){
 const r=161-d,H=Math.max(...B);
 const apex=(a,s)=>{a=a.slice(s,s+r+1);while(a.length>1){for(let i=0;i<a.length-1;i++)a[i]=Math.abs(a[i+1]-a[i]);a.pop();}return a[0];};
 if(apex(B,0)!==6||apex(B,4)!==8)throw Error('reference');
 const bad=B.map((u,i)=>{for(let y=u%4;y<=H;y+=4)if(y!==u){let a=B.slice();a[i]=y;if(apex(a,0)<=4||apex(a,4)<=6)return y;}return null;});
 console.log(d,H,B,bad);
}
```
