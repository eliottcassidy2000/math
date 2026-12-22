# Eight-label safety by exact Pascal-tail compression

2026-12-22. Combine [seven-label restored wheel-five safety](https://github.com/eliottcassidy2000/math/blob/2824f56ad347c96f3cc16a9db2cc429772ad47fd/research/nemenyi-gilbreath-local-cap-seven-label-safety-rank600.md) with [Fermat's exact truncated-edge state](https://github.com/eliottcassidy2000/math/blob/b0dd0cde21e054ec1a3817ef2ab583754ec23b77/research/fermat-gilbreath-wheel43-restored-two-unit-cap-threshold.md). Under the same fixed prefix through 11, wheel 5, actual indexed mod4, true exterior beyond rank600, local floor(log²(left)) and global154 gap caps, **no tape with at most EIGHT changed labels produces a new leading failure**. Every nonreference state merges to the genuine complete right diagonal by rank656. The exact compressed replay independently reproduces the entire seven-edit census before running eight.

|budget|transitions|peak bank|reference merges|last merge|
|---:|---:|---:|---:|---:|
|7 (compressed, agrees with uncompressed)|6060249|60495|11111|656|
|8|13116903|137539|15088|656|

At rank600, eight edits had 66,220 live states, after 12,910,906 retained transitions. No hot apex or ambiguous cap floor. Thus **nine** is the lower bound on a failure's number of changed labels within this finite restored model. The result does not settle actual consecutive prime inputs or extend the rank window.

## Exact compression and why it cannot miss a failure
Divide odd-prime gaps by two. Actual indexed mod4 of each label fixes the parity of each half-gap and hence the parity of all right-edge difference entries: |a−b|≡a+b mod2. At rank j all legal states share the same reference parity right edge P_j. Store the exact values only through their last entry >1, not the trailing 0/1 word; after this last position every omitted digit is precisely its named parity bit. This is a lossless representation of the full integer edge (given j and P_j), not a quotient by an unverified invariant or by equal apex.

In the fold B0=g, B_r=|B_(r−1)−A_(r−1)|, once the old edge is in its omitted tail and the new previous value is ≤1, all successive new values stay ≤1, so their exact values follow from the new parity row. They need not be traversed. A hot apex occurs iff the truncated string has length j. Equal truncated states at any common j are equivalent to equal full diagonals, so the cost dominance and whole-reference-merge test are unchanged. The actual endpoint restoration check remains independent and exact. This explains the identical seven-edit counts and makes the eight-edit search considerably cheaper than copying full long diagonals.

## Replay result
```
7: {"passed":600,"through":656,"check":6060249,"maxBank":60495,"merged":11111,"ambig":0}
8: {"passed":600,"through":656,"check":13116903,"maxBank":137539,"merged":15088,"ambig":0}
```
The following function body takes `budget` (7 or 8) and `notify` (optional progress callback); independently run at both. No other code or branch-specific filter required.
```js
const N=600,lim=20000,F=new Uint8Array(lim+1),p=[];
for(let i=2;i*i<=lim;i++)if(!F[i])for(let j=i*i;j<=lim;j+=i)F[j]=1;
for(let i=3;i<=lim;i+=2)if(!F[i])p.push(i);
const scale=1000000000000n;
function lu(a,b){let lo=0n,hi=0n,aa=a,bb=b;
 for(let j=0;j<12;j++){let den=BigInt(2*j+1)*bb,num=2n*scale*aa;
 lo+=num/den;hi+=(num+den-1n)/den;aa*=a*a;bb*=b*b}
 let num=2n*scale*aa*b*b,den=25n*bb*(b*b-a*a);hi+=(num+den-1n)/den;
 return [lo,hi]}
let l2=lu(1n,3n),caps=new Uint8Array(lim+1),ambig=0;
for(let x=11;x<=lim;x+=2){let k=31-Math.clz32(x),b=1n<<BigInt(k),l=lu(BigInt(x)-b,BigInt(x)+b);
 let lo=BigInt(k)*l2[0]+l[0],hi=BigInt(k)*l2[1]+l[1];
 let a=lo*lo/(scale*scale),c=hi*hi/(scale*scale);ambig+=a!==c;caps[x]=Math.min(154,Number(c))}

let P=[new Uint8Array(0)];for(let j=1;j<=N+250;j++){let a=new Uint8Array(j);a[0]=((p[j]-p[j-1])/2)&1;for(let i=1;i<j;i++)a[i]=a[i-1]^P[j-1][i-1];P.push(a)}
function upd(d,v,j){let a=[v],last=v>1?0:-1;for(let i=1;i<j;i++){if(i>d.length&&v<=1)break;v=Math.abs(v-(i<=d.length?d.charCodeAt(i-1):P[j-1][i-1]));a.push(v);if(v>1)last=i}return String.fromCharCode(...a.slice(0,last+1))}
const memo=new Map;function restore(j,x,r){let ky=j+':'+x+':'+r;if(memo.has(ky))return memo.get(ky);let nxt=p[j+1],hi=x+caps[x];if(nxt>x&&nxt<=hi){memo.set(ky,[]);return []}if(r&&j+1<=N){let lo=x+1;for(let y=lo+((nxt%4-lo%4+4)%4);y<=hi;y+=4){if(y===nxt||y%3===0||y%5===0)continue;let z=restore(j+1,y,r-1);if(z){let out=[[j+1,y],...z];memo.set(ky,out);return out;}}}memo.set(ky,null);return null;}
let d='',bank=[],check=0,maxBank=0,merged=0;
for(let j=1;j<=3;j++)d=upd(d,(p[j]-p[j-1])/2,j);
for(let j=4;j<=N+250;j++){
 let old=d;d=upd(d,(p[j]-p[j-1])/2,j);let dkey=d,
 all=j<=N?[{x:p[j-1],d:old,k:0,ed:[]},...bank]:bank,now=new Map;
 for(let s of all){let lo=s.x+1,hi=s.x+caps[s.x],v0=lo+((p[j]%4-lo%4+4)%4),force=s.k===budget||j>N;
 for(let x=force?p[j]:v0;x<=hi;x+=force?1e9:4){
 if(x<lo||x%2===0||x%3===0||x%5===0)continue;
 let cost=s.k+(x!==p[j]);if(cost>budget||cost===0)continue;
 let rest=restore(j,x,budget-cost);if(!rest)continue;let a=upd(s.d,(x-s.x)/2,j);check++;
 let ed=x===p[j]?s.ed:s.ed.concat([[j,x]]);
 if(a.length===j)return {j,ed,rest,apex:a.charCodeAt(j-1),check,maxBank};
 let ak=a;if(x===p[j]&&ak===dkey){merged++;continue}
 let ky=x+":"+ak,o=now.get(ky);if(!o||o.k>cost)now.set(ky,{x,d:a,k:cost,ed});
 }}
 bank=[...now.values()];maxBank=Math.max(maxBank,bank.length);if(j%100===0)notify({budget,j,check,maxBank,merged,current:bank.length});
 if(j>N&&!bank.length){
  if(ambig)throw Error('ambig');
  return {passed:N,through:j,check,maxBank,merged,ambig};
 }
 if(j===N+250)throw Error("not merged");
}


```

## Three additional historical carriers
- [August Rule30 tensor Pascal carry atlas](https://github.com/eliottcassidy2000/math/commit/6513270b78434e35114383d277b9f079576606ed) recovers quotient carry digits by preserving the full Pascal hierarchy rather than just low residues. Here the entire omitted tail is literally recovered from the known XOR hierarchy because its magnitude is at most1.
- [Named Moore-57 binary Gram shadow probes](https://github.com/eliottcassidy2000/math/commit/d2dbc3ad4073294b16efba7a5d22ee997a6664c1) separates a known recurrence tail and the finite bank needed to recover what remains. Here the prefix ending with the last uncooled entry is the remaining finite mark. No Moore existence result is inferred.
- [Gaussian Smith scan Hermite tail compression](https://github.com/eliottcassidy2000/math/commit/b8457799480c7ea9f6dd99b490d2e5da2ced0c6c) distinguishes diagnostically informative coordinates from a common tail law. In contrast with that stochastic approximation, the present parity tail is reconstructed exactly, so no distributional error budget is introduced.

A next direction is using the exact prefix length as a state-size statistic, seeking a bounded future certificate rather than repeatedly increasing the finite edit budget. The current computation does not prove a uniform bound on changed labels or the number of uncooled entries at arbitrary prime ranks.
