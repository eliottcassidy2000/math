# Four sharp shift-15 classes do not admit nested cap-optimal reserves

[Cauchy’s nested construction](https://github.com/eliottcassidy2000/math/blob/64c489f019ec7e031c0e8bc0af7ab23332d4e7b5/research/gilbreath-shift-fifteen-nested-optimal-frozen-reserve-prefixes.md) works for two important frozen classes. The same property fails for the four separate cap-109 starts below, all from the [four-class common-reserve stock](https://github.com/eliottcassidy2000/math/blob/8bc4948a51d0ad4e5e0db4d40a54d14bd31aa8ab/research/gilbreath-shift-fifteen-four-class-universal-reserve-price.md). The first reserve bank must minimize both count and largest prime; the upgrade is allowed any larger prime but cannot move an assigned residue. We keep the original odd-prime cover and parity fixed.

| Base start prefix (full start in replay) | One-loss optimum | Two-loss optimum | Best two-loss upgrade keeping a cap-optimal one-loss bank |
|---|---:|---:|---:|
| 105444218… | 103 | 248 | **249** |
| 180114633… | 103 | 249 | **250** |
| 276717310… | 103 | 248 | **249** |
| 115744111… | 104 | 248 | **249** |

This is not the global frozen optimization over base classes. It prices a specific operational constraint on upgrading an existing certificate, not endpoint primality.

## Why prime 167 cannot keep its assignment

Write c(x) for the original multiplicity. To survive one loss, the private sites c(x)=1 each need one new contact. In each class exactly eight of the ten early prime colors can double-hit these sites, and the matching in the replay attains all eight. At a sharp one-loss cap every early prime is present: the number of primes up to that cap equals the optimum count. In such a bank the ten early colors must jointly protect 18 distinct private sites. If 167 contributes no private site, the remaining nine colors protect at most 9+8=17 there. So 167 must touch a private site.

For two losses, reaching the unrestricted optimum requires all ten early colors to double-hit needed positions. At color 167 the **only** legal pairs whose endpoints both have original multiplicity at most two are **(1,168)** and **(2,169)**. Every endpoint of either originally has multiplicity two. Thus 167 must switch away from its private-site assignment. If it is pinned, at most nine early double-hit savings remain, so the best upgrade costs at least one additional prime.

The replay gives the matching upper bounds. One common nine-color assignment covers 17 private sites without overfilling any two-loss demand. For the one-loss bank, assign 167 to a remaining legal private site and use singleton primes for all leftover demand. This reaches the sharp count and cap. With that same assignment at two losses, the ten early colors supply 19 usable incidences. Retain the old singleton primes and append singleton primes for the remaining deficits. No retained singleton is wasted: it paid one unit of previously unmet demand, and demand increases. That attains the one-prime upgrade penalty exactly. Without the nesting constraint, assign 167 to (1,168) instead, for 20 usable incidences and the unconstrained two-loss optimum.

```js
const S=["105444218720505187697860336410884988326952133","180114633706432652547716264530048736325885553","276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543"], H=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!H.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const A=Array.from({length:107},(_,i)=>i+3).filter(prime), B=[113,127,131,137,139,149,151,157,163,167];
const match=[[163,2,165],[157,5,162],[151,3,154],[149,9,158],[137,6,143],[139,8,147],[131,11,142],[127,14,141],[113,17,130]];
const want=[[103,248,249],[103,249,250],[103,248,249],[104,248,249]];
const legal=(p,x)=>H.every(h=>(h-x)%p!==0);
for(const [j,idx] of S.entries()){
  const s=BigInt(idx), d=x=>A.filter(p=>(s+2n*BigInt(x))%BigInt(p)===0n).length;
  if(s%2n!==1n||H.some(d)||X.some(x=>!d(x)))throw Error('cover');
  const small = B.map(p=>[p,X.filter(x=>X.includes(x+p)&&legal(p,x)&&d(x)<=2&&d(x+p)<=2)]);
  if(JSON.stringify(small.at(-1))!=="[167,[1,2]]"||[1,2,168,169].some(x=>d(x)!==2))throw Error('lower');
  const pairColors=small.filter(([p,L])=>L.some(x=>d(x)===1&&d(x+p)===1));
  if(pairColors.length!==8)throw Error('first lower');
  const init=match.map(([p,x,y])=>{if(y-x!==p||!legal(p,x))throw Error('pair');return [p,x];});
  const count=(B,x)=>B.filter(([p,y])=>(x-y)%p===0).length;
  const v=X.find(x=>d(x)===1&&!count(init,x)&&legal(167,x));if(v===undefined)throw Error('singleton');
  const b1=[...init,[167,v]],b2=[...init,[167,1]];
  const spend=(L,r)=>X.reduce((n,x)=>n+Math.min(count(L,x),Math.max(0,r+1-d(x))),0);
  if(spend(b1,1)!==18||spend(b1,2)!==19||spend(b2,2)!==20)throw Error('credits');
  const total=(L,r)=>L.length+X.reduce((n,x)=>n+Math.max(0,r+1-d(x)-count(L,x)),0);
  const out=[total(b1,1),total(b2,2),total(b1,2)];
  if(out.join()!==want[j].join())throw Error('plateau');
}
```
