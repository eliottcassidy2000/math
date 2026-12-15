# An actual prime-panel exit can regain height from a late interior winner

Extend [Littlewood's exact above-cap survivor test](https://github.com/eliottcassidy2000/math/blob/acb8b6944fa6e189c53f21b179f3dd4337ae7d1c/research/gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md) below the cap. The useful extra mark is the index of the *last* interior winner, together with the incoming height there.

A maximal consecutive-prime block in one residue class modulo 2M has its internal half-gaps divisible by M. Let a_0,...,a_(m-1) be the rightmost heights of the successive absolute-difference rows of this internal half-gap block. On adjoining the first exit prime, its initial half-gap is g, and its exact right edge is x_0=g, x_(j+1)=|x_j−a_j|. In particular x_j ≡ ±g mod M and delta=min(g mod M,M−(g mod M))>0.

For every prefix of r folds: if no interior parent wins (a_j>x_j), the ending height is exactly g−sum_{i<r} a_i. If the last interior win is at j<r, the exact ending height is
    a_j − x_j − sum_{j<i<r} a_i.
This gives the upper certificate, without computing edge flips,
    x_r <= max( g−sum_{i<r} a_i, max_{j<r}(a_j−sum_{j<i<r} a_i−delta)).
Proof: unwind the strictly subtractive tail from the last reversal, or from the exit if there is none. In particular if g−sum a_i <= H, the only possible source of a terminal height >H is an internal driver whose height exceeds its entire suffix toll by more than H+delta. A residue that survives does not say which parent last supplied the integer height. A second exact accounting identity is x_r=g−sum a_i+2 sum_{j<r, a_j>x_j}(a_j−x_j).

## Finite actual-prime test

Sieve all odd primes <=20,000,000 and take, for each requested modulus, every maximal monochromatic run with at least six primes and a following exit within the sieve. The results count one full exit trace per panel:

| modulus | panels | no reversal | terminal higher than initial | terminal equals residue floor | max terminal |
|---:|---:|---:|---:|---:|---:|
| 4 | 9014 | 536 | 1586 | 4796 | 53 |
| 6 | 8539 | 380 | 1848 | 2874 | 55 |
| 8 | 62 | 6 | 14 | 28 | 23 |
| 10 | 48 | 2 | 3 | 21 | 12 |
| 12 | 69 | 1 | 11 | 41 | 27 |

At modulus six, the consecutive primes
    10156049,10156187,10156199,10156217,10156229,10156247,10156253 | 10156261
have interior right-edge drivers (3,6,3,3,3,57). The exit half-gap 4 folds to (1,5,2,1,2,55): its early height is below the core cap and its large terminal value comes from the final interior win, not from an initially large exit or a new residue. The certificate is exact here, since the incoming height 2 at the final step is explicit. The mod-4 sample 8421251,8421403,8421407,8421419,8421463,8421487 | 8421493 has exit 3 and terminal 51 for drivers (12,10,6,6,52). No extrapolation to all prime sizes or the wall at prime 2.

Archive transfers: [relative hot-rib lifts](https://github.com/eliottcassidy2000/abstract-structures/commit/3b3388c3cc470a564b6a42f1fed392b15c6a9e48) tell us not to replace the incoming parent by its residue; [Volterra winner words](https://github.com/eliottcassidy2000/abstract-structures/commit/63d722b3620551a477780b919600ad8c4ffcec55) suggest keeping the ordered tail; [two-residue-strip seams](https://github.com/eliottcassidy2000/abstract-structures/commit/ce376feffb40378072e4ba6ac3d4add370e3cc92) separate a modular obstruction from the possible integer rebound.

## Replay

```js
const replay=()=>{
const limit=20000000, z=new Uint8Array(limit+1),p=[];
for(let i=2;i*i<=limit;i++)if(!z[i])for(let j=i*i;j<=limit;j+=i)z[j]=1;
for(let i=3;i<=limit;i+=2)if(!z[i])p.push(i);
const mods=[4,6,8,10,12,16,24,30], stats={};
for(const Q of mods){
 let sum=[0,0,0,0,0,0], high=0,maxlen=0,strong=null,rebound=null,maxAmp=0;
 for(let l=0;l<p.length-1;){let r=l;while(r+1<p.length&&p[r+1]%Q===p[l]%Q)r++;if(r+1===p.length)break;
  if(r-l>=5){
   const M=Q/2,g=(p[r+1]-p[r])/2, g0=g,row=[];
   for(let j=l;j<r;j++)row.push((p[j+1]-p[j])/2);
   const rib=[],edge=[g];let S=0,x=g, flips=0,refund=0; const size=row.length;
   for(let n=size;n>=1;n--){const a=row[n-1];rib.push(a);S+=a;if(x<a){flips++;refund+=2*(a-x);}x=Math.abs(x-a);edge.push(x);for(let j=0;j<n-1;j++)row[j]=Math.abs(row[j+1]-row[j]);}
   const floor=Math.min(g%M,M-g%M);
   if(x!==g-S+refund || (flips===0)!==(g>S) || !floor || x<floor || (x%M!==g%M&&x%M!==(M-g%M)))throw Error("identity");
   sum[0]++;sum[1]+=flips===0;sum[2]+=x>g;sum[3]+=x===floor;sum[4]+=x>=M;sum[5]+=flips;maxlen=Math.max(maxlen,size+1);
   if(x>maxAmp){maxAmp=x;strong={p:p.slice(l,r+2),g,S,x,rib,edge};}
   if(x-g>high){high=x-g;rebound={p:p.slice(l,r+2),g,S,x,rib,edge};}
  }
  l=r+1;
 }
 stats[Q]={sum,maxlen,maxAmp,strong,rebound};
}
return {limit,primeCount:p.length,stats};
};
const out=replay(), rows=[4,6,8,10,12].map(Q=>[...out.stats[Q].sum.slice(0,4),out.stats[Q].maxAmp]);
if(JSON.stringify(rows)!=="[[9014,536,1586,4796,53],[8539,380,1848,2874,55],[62,6,14,28,23],[48,2,3,21,12],[69,1,11,41,27]]") throw Error(JSON.stringify(rows));
console.log(out);
```
