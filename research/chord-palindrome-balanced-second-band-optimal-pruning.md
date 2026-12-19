# A second full band of sharp palindrome pruning budgets

In the [balanced palindrome Hamilton code](./chord-palindrome-balanced-complete-low-gap-prefix.md) let m≥5 and q=2^(m−2). With e deletions, the optimum minimum count separation for all 0≤e≤2m−4 is the (e+1)-st value in the following list:
```
12q−6·2^j−2 (j=m−2,...,1), 12q−10,
18q−6·2^j−2 (j=m−3,...,1), 18q−10.
```
There are 2m−3 values. The omitted 15q−12 is a genuine nonunit adjacent gap, but it disappears with the shared-endpoint deletion first exhibited by [Euler](./chord-palindrome-balancing-prune-first-nonunit-shared-endpoint.md). The optimum e=m−1 starts the second band at 15q−2, while e=2m−4 ends it at 18q−10. The law is unchanged by the fixed collars.

## No new conflict before the second band ends

A unit step L01→L10 has gap g(z)=6z+2+2(z mod 2), with z the prefix stripped of its leading one, of weight m−2. The previous band covers z below bit m−1. For g≤18q−10 we need z<3q. If the highest bit is m−1 (of value 2q), then z=2q+w with w<q and w of weight m−3. Hence w has exactly one missing position in its m−2 sites: w=q−1−2^j, j=0,...,m−3. Substituting gives the second band. All unit steps in both bands are mutually disjoint, starting with suffix 01 and ending with suffix 10.

The bounds in the previous paper exclude nonunit gaps ≤18q−10 except possibly the a=2,b=0 family: the bound for a=3 is 18q, larger a or a=2,b≥1 cost ≥24(q−1), and a=1,b≥1 cost at least min(30q−18,48q−34). For the a=2,b=0 family the exact cost is 15(2z+1)+1+2d, d the last bit of L. The smallest z is q/2−1; the next is 3q/4−1, by moving its highest low bit up one site. The latter and all greater z cost ≥(45/2)q−14>18q−10. The only surviving nonunit gap 15q−12 is therefore the known one sharing an endpoint with the closest unit gap 6q−2.

## Upper and lower bounds for pruning

Beating a listed distance requires touching each unit pair through that entry, impossible with one fewer deletion because they are disjoint. For an attaining construction, touch the first e unit pairs. When e≥m−1, use the shared endpoint on the first unit pair to delete the nonunit gap at the same time. Any new gap either includes an above-band adjacent gap, or merges the complete two-edge component at that shared endpoint. In the latter case it is (6q−2)+(15q−12)=21q−14>18q−10. So no newly joined pair spoils the optimum. For e<m−1, the first-band result already handles the nonunit gap because it is above that band.

The ordinary sorted-line greedy replay that follows chooses the first surviving label, then repeatedly keeps the first one at least the requested distance away. The earliest choice leaves every later option available and maximizes the number retained. This independently checks the pruning optima through m=9.

```js
function* words(h,k,s=""){if(!h){if(!k)yield s;return}if(h>k)yield*words(h-1,k,s+"0");if(k)yield*words(h-1,k-1,s+"1");}
const rev=s=>[...s].reverse().join("");const comp=s=>s.replace(/./g,d=>1-d);
function H(s){let a=0n,r=0n,p="0";for(const c of s){if(c==="0")r+=a+BigInt(p==="1");a=2n*a+BigInt(c==="1");p=c}return r;}

for(let m=5;m<=9;m++){
 let labels=[...words(2*m,m)].filter(s=>s[0]==="1"), C=labels.map(s=>H(s+rev(s)));
 let q=1n<<BigInt(m-2); 
 const U=[]; for(let j=m-2;j>=0;j--)U.push(j?12n*q-6n*(1n<<BigInt(j))-2n:12n*q-10n);
 for(let j=m-3;j>=0;j--)U.push(j?18n*q-6n*(1n<<BigInt(j))-2n:18n*q-10n);
 for(let e=0;e<U.length;e++){
   function needed(g){let i=0,d=0;for(let j=1;j<C.length;j++){if(C[i]-C[j]<g)d++;else i=j;}return d;}
   if(needed(U[e])>e||needed(U[e]+1n)<=e)throw [m,e];
 }
}
```

## Other mechanisms that helped distinguish the tests

- [Low-bandwidth forbidden chords](./dark-circle-forbidden-chords-sharp-half-density-bandwidth.md): a large interface can protect a local threshold. Here strictly over-threshold gaps act as separators and one live two-edge component governs the only saving.
- [Prime endpoint transfers](./gilbreath-span-collisions-are-unit-endpoint-transfers.md): a separate example where keeping named endpoints converts whole-cone equality into a local repair. This palindrome threshold is not a result for actual prime gaps.
- [Three spine reversals](./chord-disk-three-spine-reversals-first-63.md): changing tournament comparisons adds outputs, whereas pruning here removes addresses to spread existing outputs. Nothing here makes an excluded Chan–Pak count appear.
