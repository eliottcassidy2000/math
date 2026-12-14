# A minimum-displacement wall lift has one exact contraction

[Hadamard](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/518a44bb88b7a03a7ec17d9a893bf8c99afe3134/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md) fix the exact consecutive prime prefix and change its last prime. The new endpoint remains prime, but may skip the immediate next prime. Here we quantify how much displacement the folds consume, and determine the exact structure of a lift change at the smallest permitted displacement.

For any fixed drivers \(d_t\ge0\) along the affected diagonal, compare trajectories \(u_{t+1}=|u_t-d_t|\), \(v_{t+1}=|v_t-d_t|\). Let \(\Delta=v_0-u_0>0\) be a multiple of \(2H\), where \(H\) is a power of two at least four. Assume the entire situated lower chart agrees modulo \(H\); equivalently \(u_t\equiv v_t\bmod H\) at every changed cell. At a strict straddle of the driver the distance drops by exactly \(2\min(u_{t+1},v_{t+1})\). At a nonstraddle or tie it is unchanged. Since the distance at every step is a multiple of \(H\), every strict contraction is a positive multiple of \(H\).

It follows that the top lift bit changes iff the *sum of the contraction sizes divided by \(H\)* is odd. Indeed the final distance is \(\Delta\) minus the total contraction, and its residue modulo \(2H\) decides the bit. Counting just the number of straddles does not suffice: a straddle can cost more than one unit or none at a tie.

**Minimum-displacement certificate.** If \(\Delta=2H\), the higher bit changes exactly when there is one strict straddle, its two post-fold heights are \(H/2,3H/2\) in either order, and no other strict straddle occurs. Necessity: the total contraction must equal \(H\), since it is odd in \(H\)-units and at most \(2H\). Thus the sole strict contraction costs \(H\), the smaller output is \(H/2\), and the output difference is \(H\). Sufficiency: the same one contraction gives the final distance \(H\). When the original wall height is 1, the new one is then \(1+H\), since it is nonnegative. The criterion does not assume all comparisons take the eventual affine branch.

## Two exact prime witnesses at the smallest displacement

At \(H=4\), Littlewood's replacement of 23 by 31 at depth 7 uses exactly this mechanism, with driver 2 and post-fold pair (2,6). There is a second witness at depth 8: keep the full consecutive prefix \(2,3,5,7,11,13,17,19,23\), replace only 29 by 37, and obtain the same entire mod-4 chart and the same input labels mod 8. The wall height moves from 1 to 5. On the changed diagonal the drivers are \((4,2,0,0,0,0,2,1)\), with solely the penultimate driver 2 giving a strict contraction. Both fixtures skip two primes, counting the omitted immediate successor itself.

An exact scan at depths 1 through 8192, for each of the 32 following replacement primes, found 210 aliases at \(H=4\), none at \(H=8,16,32\), no one-skipped-prime alias at \(H=4\), and just the two displayed two-skipped-prime aliases. They are also the only \(H=4\) matches at displacement 8 in this scan. These exclusions are finite: no claim that one skipped prime is globally impossible. The exact formulas are deterministic and do not control which prime is the first permitted endpoint.

## Archive dictionary

[Staircase address and survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) keeps the sibling height as its own mark. The [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguishes the first hit from merely finding a compatible site. [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinguishes preserving lower digits from knowing the order at a fold. Here the missing data are both the location and the exact charged size of a straddle. None replaces the immediate-next-prime requirement.

```js
const L=160000,A=new Uint8Array(L);const P=[];
for(let i=2;i<L;i++)if(!A[i]){P.push(i);if(i*i<L)for(let j=i*i;j<L;j+=i)A[j]=1;}
const N=8192,K=32,mods=[4,8,16,32],first=new Map(),totals=new Map(),two=[],countByH=[0,0,0,0],mind=[];let old=[1];
for(let n=1;n<=N;n++){
 const g=P[n+1]-P[n],now=[g];for(let j=0;j<n;j++)now.push(Math.abs(now[j]-old[j]));
 for(let k=1;k<=K;k++){
   const extra=P[n+1+k]-P[n+1];if(extra%8)continue;
   let z=g+extra,level=64;
   for(let j=0;j<n;j++){
     z=Math.abs(z-old[j]);while(level>=4&&(z-now[j+1])%level)level>>=1;
     if(level<4)break;
   }
   for(const [ix,H] of mods.entries())if(level>=H&&!(extra%(2*H))&&(z-now[n])%(2*H)){
     countByH[ix]++;if(H===4&&k===2)two.push([n,...P.slice(n,n+4),now[n],z,extra]);if(extra===2*H)mind.push([n,H,k,extra]);const key=H+":"+k, a=first.get(key);totals.set(key,(totals.get(key)??0)+1);if(!a)first.set(key,{H,k,n,primes:P.slice(n,n+k+2),old:now[n],new:z,chartn:level});
   }
 }
 old=now;
}
console.log({two,countByH,minimal:mind.slice(0,12),count:[...totals].filter(([k])=>+k.split(":")[1]<=3),first:[...first.values()].filter(q=>q.k<=3||q.H>=8).slice(0,60)});
if(two.map(x=>x[0]).join()!=="7,8"||countByH.join()!=="210,0,0,0"||mind.map(x=>x[0]).join()!=="7,8"||totals.get("4:1"))throw Error("finite replay");

```
