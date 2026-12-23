# Pass 166/223 — overlapping mod-four read bank repairs the last trace bit with one lie

Manifest 000151 title only. Independent continuation of [unique half-sum bit](https://github.com/eliottcassidy2000/math/commit/f6261abfbf9775b088342157f4e9a45647ad492d). We distinguish physical raw mod4 reads from derived half-sum bits: overlapping subsets are not independent.

## Exact binary target reduction
In saturated unsigned coordinates x∈Z^8 the signed kernel is sign(x)=0 mod2, with sign character mask30. The ordinary binary bank reads the rank-seven image on this signed lattice, so suppose those seven bits are trusted. This fixes x mod2. Two candidates then differ by 2u, where u∈Z^8; the remaining bit differs exactly when sign(u)=1 mod2 (parity of the doubled signed coordinate). Raw valuation differences mod4 are 2 times the unsigned binary row on u. Thus target separation for bank S is delta(S)=min_{u∈F2^8: sign(u)=1} #{p∈S: r_p·u=1}. All 128 such u are possible differences of actual profiles in a common base fiber: use saturated signed kernel vector 2u and add a sufficiently large common nonnegative baseline. Hence correcting L wrong raw mod4 receipts and E erasures requires and suffices delta(S)>2L+E. This is a coset-distance problem, not recovery of the entire high-bit vector.

## Half-sum geometry and raw bank
Among all 16-row subsets exactly 256 xor to sign mask30. Subset length histogram:
{"2":1,"3":2,"4":7,"5":26,"6":44,"7":46,"8":48,"9":46,"10":27,"11":8,"12":1}
Their halved values give 112 distinct parity rows on the signed lattice, each with odd coefficient on the missing bit. The largest number of pairwise disjoint sign-recovery subsets is two; shortest disjoint pair uses six underlying reads: {149,67} and {317,29,431,7}. Three physically disjoint majority receipts are impossible in the original 16-bank, despite many overlapping derived sums. Treating all 256 derived bits as independently corruptible would misrepresent the physical error model.

The original raw mod4 bank has delta=2, uniquely attained by unsigned input mask72, with support {29,67}. One lie is impossible even using all16 raw reads. Add prime79: its saturated unsigned row has mask188, and dot(mask188,mask72)=1. Therefore new delta=3 exactly. The smallest restricted banks inside these 17 named probes are:
[{"t":1,"best":2,"c":2,"ex":[[149,67],[317,79]]},{"t":2,"best":4,"c":1,"ex":[[317,149,67,79]]},{"t":3,"best":8,"c":4,"ex":[[449,317,29,1733,149,2,67,79],[317,29,1733,569,149,53,67,79],[317,29,431,337,149,53,67,79],[449,317,29,337,149,67,71,79]]}]
Clean decode costs 2; one erasure costs 4, exactly the two disjoint pairs {149,67} and {317,79}; one lie costs 8, with four optimal banks. No claim of global minimality over primes outside these17 is made.

## Replay certificate
Unsigned row masks in original order, followed by prime79:
[[449,180],[317,162],[29,136],[23,104],[1733,206],[431,220],[7,232],[179,134],[569,144],[337,130],[37,37],[149,18],[2,236],[53,200],[67,12],[71,160],[79,188]].
The following checks all 17-row subsets and all sign-odd differences:
```js
const rows=[[449,180],[317,162],[29,136],[23,104],[1733,206],[431,220],[7,232],[179,134],[569,144],[337,130],[37,37],[149,18],[2,236],[53,200],[67,12],[71,160],[79,188]];function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
let support=[];for(let u=0;u<256;u++)if(par(u&30)){let b=0;for(let i=0;i<rows.length;i++)if(par(rows[i][1]&u))b|=1<<i;support.push(b)}
let pop=new Uint8Array(1<<rows.length);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
for(let t=1;t<=3;t++){let best=99,count=0;for(let mask=0;mask<pop.length;mask++){if(pop[mask]>best)continue;if(support.every(x=>pop[x&mask]>=t)){if(pop[mask]<best){best=pop[mask];count=0}count++;}}console.log(t,best,count);}
```
Outputs 1 2 2; 2 4 1; 3 8 4. To verify the disjoint-set claim list subsets of first16 whose xor equals30; among the 256 possibilities search disjoint pairs and triples (triple test fails). Mask188 at79 derives from saturated H in pass165 by v_79(T3(d)) on kernel coordinates. This is a direct physical read test, not presumed independent errors.

Archive roots: [inverse Pascal coset distance](https://github.com/eliottcassidy2000/math/commit/b3eb88c471bc705c500fc4363e2106b8eb52cc80), [26 disjoint wheel routes](https://github.com/eliottcassidy2000/math/commit/5b93f0e1d683c408f08c6487088613a1d72bb878), [overlapping punctures lower Griesmer cutoff](https://github.com/eliottcassidy2000/math/commit/01e552a8f6ecefe1aecc4013b1c7b0b87c1b4c93). This concretely preserves the needed bit while accounting for shared reads, in the spirit of Shannon's no-reread erasure problem. Next optimize broader prime bank and test adaptive raw queries.
