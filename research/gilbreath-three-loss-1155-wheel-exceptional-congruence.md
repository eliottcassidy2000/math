# The prime 11 resolves nine additional phases of the exceptional 105 wheel

The [105-wheel certificate](https://github.com/eliottcassidy2000/math/blob/e62f7ee4e17cd78ddd89875c70785cd41f97b4c1/research/gilbreath-three-loss-combined-105-wheel-single-residue.md) says that below 191263221309169293748774, an odd first-failure route losing exactly three units has plateau H≡−2 mod105. Keeping that residue and adjoining 11 yields a sharper congruence screen: **if the primes are below 188127759009424639490648, then H≡−2 mod1155**. This is a smaller endpoint range than the 105 result, but a strictly finer surviving congruence. It is not a verification of Gilbreath below that endpoint.

Take W=1155 and vertices the 480 units. The cost on x→y is the least t≥0 with y−x≡2(1+Ht) mod W, dominated by each corresponding actual gap quotient. H is a unit by the [factor cutoff](https://github.com/eliottcassidy2000/math/blob/1aff76cc4a5ee173581174d3d30165da6e646cf1/research/gilbreath-odd-three-loss-factor-cutoff-from-ranked-odd-row.md), so ten lifts remain of H≡103 mod105. Their exact minimum cycle means in increasing order of H are:
```
H       103    208  313  523    628    733    838    943      1048     1153
mean    48/61  1    2    36/37  47/52  32/29  39/43  104/103  131/157  1/2
```
The residue 418 is removed (divisible by 11). Each lower bound is certified by a vertex potential, and sharpness by a cycle of tight edges. The H=103 row is the bottleneck below the old threshold: adding 11 costs a genuine extra amount but does *not* give the previous 4/5 rate on every newly excluded class. Longer wheel choices thus require tracking the exact rate and not just naming the exceptional residue.

For a row of mean a/b and potential range R, the actual quotient sum for L gaps is at least ceil((aL−R)/b), by telescoping the certificate. Use L=345744867380 and H≥345744867421 from the previous proof, then round H up separately to its named residue modulo 1155. This gives the displayed fence; the omitted class 1153 has a valid alternating-cost two-cycle, so the wheel itself cannot charge it further.

The [prime-power carried-period law](https://github.com/eliottcassidy2000/math/blob/cc922a62357f368297d7d448d959127a1e3265f6/research/gilbreath-prime-power-wheel-carried-period-exact-tariff.md) is a distinct refinement about repeated word coverage; [Christoffel positive-span covering](https://github.com/eliottcassidy2000/math/blob/cf374b78e3b3c1346b29bd5fb32f8b884806f10c/research/ramanujan_gilbreath_wheel_positive_span_christoffel_cover.md) keeps span information that a residue graph forgets; the [ternary repair alternation](https://github.com/eliottcassidy2000/math/blob/7964585134d2ff271ef5178595bf765e7b4b4351/research/gilbreath-ternary-charge-two-repairs-alternate.md) gives the physical motivation for considering paired repairs together. None makes a closed wheel cycle realizable by consecutive primes.

## Independent verifier

```js
const W=1155, U=Array.from({length:W},(_,x)=>x).filter(x=>x%3&&x%5&&x%7&&x%11);
const I=new Int16Array(W).fill(-1); U.forEach((x,i)=>I[x]=i);
const rows=[[103,48,61],[208,1,1],[313,2,1],[523,36,37],[628,47,52],
            [733,32,29],[838,39,43],[943,104,103],[1048,131,157],[1153,1,2]];
const full=U.filter(h=>h%105===103);
if(full.join()!=rows.map(row=>row[0]).join()) throw Error("classes");
const L=345744867380n,H0=345744867421n;let fence=null;
for(const [h,a,b] of rows) {
  const to=(x,t)=>I[(x+2*(1+h*t))%W], E=[];
  for(let i=0;i<U.length;i++) for(let t=0;t<=30;t++) {
    const j=to(U[i],t); if(j>=0)E.push([i,j,t]);
  }
  const d=new Int32Array(U.length);
  for(let it=0;it<U.length;it++) {
    const old=d.slice(); for(const [i,j,t] of E)d[j]=Math.min(d[j],old[i]+b*t-a);
  }
  for(let i=0;i<U.length;i++)for(let t=0;t<W;t++) {
    const j=to(U[i],t);
    if(j>=0 && b*t-a+d[i]-d[j]<0) throw Error("invalid potential");
  }
  const A=U.map(()=>[]);
  for(const [i,j,t] of E)if(b*t-a+d[i]-d[j]===0)A[i].push(j);
  const state=new Uint8Array(U.length);
  function tightCycle(i) {
    if(state[i])return state[i]===1;
    state[i]=1;for(const j of A[i])if(tightCycle(j)) return true;
    state[i]=2;return false;
  }
  if(!U.some((_,i)=>tightCycle(i)))throw Error("no tight cycle");
  if(h===1153)continue;
  const R=Math.max(...d)-Math.min(...d), H=H0+(BigInt(h)-H0%1155n+1155n)%1155n;
  const span=2n*L+2n*H*((BigInt(a)*L-BigInt(R)+BigInt(b)-1n)/BigInt(b));
  if(fence===null||span<fence)fence=span;
}
if(fence!==188127759009424639490648n)throw Error("span");
```
