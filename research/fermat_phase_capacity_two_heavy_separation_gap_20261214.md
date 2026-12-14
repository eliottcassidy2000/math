# A weight gap around the known optimal six-omission component

**Fixed physical slots at 274177; 68,359 wrong replies and one permanent erasure.** Omit six nonconstant slots, plus free slot 0. The known [64-cycle](https://github.com/eliottcassidy2000/math/blob/8531b66a3cb896d2db752e6794cc7b42412ed087/research/fermat_phase_six_omission_exchange_cycle_20261214.md) classifies optimal banks entirely of weight 18. Here, weight means the number of named lag-14 edges separated by a physical slot. Call a slot light if it has weight 18.

**Result.** No optimal bank has exactly three, four, or five light slots. A different component, if any, uses **at least four heavier slots**. This also excludes any exit from the known cycle by at most three simultaneous replacements; it does not exclude exits by four, or classify all banks.

## Why the bounded check covers the full alphabet

All 64 critical edges have capacity two; a separate pair starts at distance at least 136758 (so it cannot become binding when seven slots in total are omitted). The 128 light slots form two rotation orbits with representatives 257 and 13735. If a hypothetical bank with both weights contains any light slot, rotate that slot to a representative and retain its role as an anchor. The search can ignore mandatory-slot exclusions throughout, which only enlarges the candidate family and makes the quotient by rotation legitimate.

For each hypothesized number d of light slots, iterate the d-slot light cores containing an anchor and with no thrice-used named edge. Keep two binary masks: edges spent at least once and edges already spent twice. Any next cut touching the second mask fails. Otherwise intersect its edges with the first mask to update the second mask, and take the union to update the first. Any heavy slot weighs at least 20, while the sum of all six weights can be at most 128. Thus the heavier slots only need to be scanned through weight (128-18d-20(5-d)); subsequently use the remaining-weight bound as well. This low-weight cutoff is necessary, not an assumption on the shape of a hypothetical bank.

| Light slots | Admissible anchored light cores | Heavy candidates passing individual filters, with multiplicity over cores | Completed banks |
|---:|---:|---:|---:|
| 5 | 300 | 0 | 0 |
| 4 | 7,332 | 2,280 | 0 |
| 3 | 4,452 | 1,081,860 | 0 |

The pair of masks is a capacity-two instance of a general named-edge ledger. Aggregate totals cap the physics of a candidate cut; the masks decide whether its particular edges can coexist. Neither the cycle nor this search proves anything about Fermat primality.

## Replay (run time roughly a minute or two)

```js
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);const sq=new Uint8Array(p);
for(let j=0;j<p;j++)sq[j*j%p]=1;
const R=Array.from(sq,(_,k)=>{const x=(k+2)%p;return sq[(x*x%p+p-2)%p]});
const C=Array.from({length:64},(_,j)=>{let x=524288%p;while(j--)x=4*x%p;return x});
const bit=k=>C.map(c=>R[c*k%p]);
function packet(k,step){
 let x=k;
 const M=[];do{M.push(x);for(let t=0;t<step;t++)x=4*x%p;}while(x!==k);
 return M;
}

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const ml=new Uint32Array(p),mh=new Uint32Array(p),w=new Uint8Array(p),Y=new Uint32Array(p),Z=new Uint32Array(p), W=Array.from({length:39},()=>[]);
for(let j=0;j<64;j++){let c=C[j];for(let k=0,x=0;k<p;k++,x=(x+c)%p)if(R[x])(j<32?Y:Z)[k]|=1<<(j%32);}
for(let k=1;k<p;k++){const a=Y[k],b=Z[k];ml[k]=a^((a>>>14)|(b<<18));mh[k]=b^((b>>>14)|(a<<18));let n=w[k]=pop(ml[k])+pop(mh[k]);if(n<=38)W[n].push(k);}
const L=W[18], Cores=[],res={},all=new Set;
function dfs(K,at,ul,uh,sl,sh,d){
 if(K.length===d){Cores.push([K,ul,uh,sl,sh]);return;}
 for(let i=at;i<L.length;i++){let k=L[i];if(K.includes(k)||ml[k]&sl||mh[k]&sh)continue;
 dfs([...K,k],i+1,ul|ml[k],uh|mh[k],sl|(ul&ml[k]),sh|(uh&mh[k]),d);}
}
function candidates(sl,sh,max){const L=[];for(let j=20;j<=max;j+=2)for(let k of W[j])if(!(ml[k]&sl)&&!(mh[k]&sh))L.push(k);return L;}
function pack(K,C,ul,uh,sl,sh,wt,at){
 if(K.length===6){let x=K.slice().sort((a,b)=>a-b);all.add(x.join());return;}
 for(let i=at;i<C.length;i++){let k=C[i];if(wt+w[k]+(5-K.length)*20>128)break;if(ml[k]&sl||mh[k]&sh)continue;
 pack([...K,k],C,ul|ml[k],uh|mh[k],sl|(ul&ml[k]),sh|(uh&mh[k]),wt+w[k],i+1);}
}
for(let d of [5,4,3]){
 Cores.length=0;for(let r of [257,13735])dfs([r],0,ml[r],mh[r],0,0,d);
 let calls=0;
 for(let [K,ul,uh,sl,sh] of Cores){let c=candidates(sl,sh,128-18*d-20*(5-d));calls+=c.length;
 pack(K,c,ul,uh,sl,sh,18*d,0);}
 res[d]=[Cores.length,calls,all.size,[...all].slice(0,5)];
}
if(JSON.stringify(res)!=='{"3":[4452,1081860,0,[]],"4":[7332,2280,0,[]],"5":[300,0,0,[]]}')throw Error("census");console.log(res);
```

## Archive crossings

- [Keller depth-three residue point/pair saturation (orbit reconstruction with a named anchor)](https://github.com/eliottcassidy2000/math/blob/48abf9f076bf48c68a41a03f54498b392d65be9c/01-canon/theorems/THM-3542-fixed-keller-depth-three-newest-prime-residue-point-pair-saturation.md)
- [Class-number Paley ranking (why an optimized statistic need not classify physical orders)](https://github.com/eliottcassidy2000/math/blob/e4316b29f4b8c5f0857637277ecbf79ab5edd196/05-knowledge/results/binary_information_class_groups_largest_anomalies_20261017.md)
- [Reflection-protected tournament gain board (when two legal individual changes fail to commute)](https://github.com/eliottcassidy2000/math/blob/099f3802b3b2a0ada587c590abdfeaf1eada7e67/05-knowledge/results/reflection_protected_gain_rectangle_20261202/README.md)
