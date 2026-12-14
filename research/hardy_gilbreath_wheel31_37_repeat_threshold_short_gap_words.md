# The wheel repeat thresholds through 31 and 37 are 58 and 66

Consider the ten [marked depth-37 templates](https://github.com/eliottcassidy2000/math/commit/9ed1dfda2caa2f2cb9904d7661f711ca55daa3b4) with arbitrary admissible connectors. Use physical gap units in the main results. Extending the [wheel-through-29 calculation](https://github.com/eliottcassidy2000/math/commit/03b5c043f96ae48c5d5b7cee1bb24f986b04d87c), the exact minimum cap allowing arbitrarily many marked cones is
```
wheel ends at p              23      29      31      37
physical repetition cap     40      46      58      66
# maximal gaps / period     12       2       2      24
```
At stage 31 an individual bridge already opens below this recurrence threshold, as in [Kaczynski's separate two-prime joint bridge test](https://github.com/eliottcassidy2000/math/commit/0fbdefac40bdba52044712ae6ba72ec035146c04). The new calculation counts the global blocking gaps, not the number of marked cones in each subcritical component. It requires one pass through the old 111,546,435-unit period, not a pass through the 3,710,369,067,405-unit final period.

## Why global wheel gaps give the repetition cap

Use half-coordinates. If the cap is smaller than a wheel's largest neighboring-unit gap, that gap repeats in every period. Each legal bounded-step strip is confined to a finite component and has a uniform bound on length. At the largest gap, take all legal sites between repetitions of any fixed marked placement, and keep the given internal offset word inside each marked cone. Every template has a permissible start by CRT (no prime through 37 exhausts its offset set), its internal steps are ≤10, and the intervening wheel-unit scan never uses a step larger than the global maximum. This gives indefinitely many marks on a periodic **wheel tape**, not a demonstration of actual prime repetition.

## Compress the new-wheel scan to old gap words

On the old wheel through 23, the largest spans of 1, 2 and 3 consecutive old gaps are 20, 23 and 29 half-units, occurring 12, 2 and 1 times per period, respectively. This is an exact one-period scan. Add p=29,31,37 as desired:
- With only 29, adjacent deletions are impossible. With 29 and 31, three consecutive interior sites have diameter ≤23, so each new prime can delete at most one of them. Hence runs of deletions have length at most two.
- With all three new primes, four consecutive deleted old sites require a repeated prime. Their diameter is ≤29, so only the endpoints can repeat and only at prime 29. This forces the *unique* old three-gap window of span 29. Five consecutive deletions are impossible, because their two overlapping four-site windows would each need their first and last sites deleted by 29, forcing consecutive sites both divisible by 29. Thus it suffices to keep old words of up to five gaps.

For any old interval with offsets S, let E be its endpoints and I its interior old sites. An interval is a single new-wheel gap exactly when both endpoints survive and every interior is deleted. Across the ∏_p p lifts of the old period (p ranges over the added primes), CRT with inclusion–exclusion gives the integer count
```
C(S) = Σ_(J⊆I) (−1)^|J| Π_(p added) [p−|(E∪J) mod p|].
```
The same lift is used for every site in a term; multiplying independent single-gap maxima would be wrong. Multiply C(S) by the old cyclic frequency of that gap word and sum. Reversing a gap word leaves C(S) unchanged. The replay validates two exact totals for every new-wheel histogram: number of neighboring gaps equals the product of the p−1 factors times the old unit count, and their lengths sum to the new period.

The unique span-29 old three-gap word has gaps (14,1,14), so the two internal sites can be deleted by 29 and 31 in either order and neither endpoint is deleted. This gives the two maximal gaps through 31. For the wheel through 37 the only possible four-deletion word is bounded by the old sites 55,773,202 and 55,773,233, giving length 31, not a maximum. The largest four-gap spans are 33. Exactly four old words of that length survive the CRT count with all three interiors deleted, each in six lifts; these give the 24 maximal gaps. The upper bounds do not assert that any actual prime gap or the prime-3 apex attains these finite-wheel examples.

## Replay

```js
const base=21,P=[1,21,441,9261,194481,4084101],Q=111546435,B=255255,core=[3,5,7,11,13,17];
const U=[];for(let i=1;i<=B;i++)if(core.every(x=>i%x))U.push(i);
let last=-1,t=0,rolling=0;const H=P.slice(1).map(x=>new Uint32Array(x));
for(let b=0;b<Q+B;b+=B)for(const u of U){
 const x=b+u;if(x>Q+100)break;if(!(x%19)||!(x%23))continue;
 if(last!==-1){rolling=(rolling*base+x-last)%P[5];t++;
   if(x>100&&x<=Q+100)for(let k=1;k<=5;k++)if(t>=k)H[k-1][rolling%P[k]]++;
 }last=x;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let k=0;k<5;k++){let count=H[k].reduce((s,x)=>s+x,0);if(count!==36495360)throw Error([k,count]);}
function countF(s,extra){
 const K=s.length-2;let n=0;
 for(let m=0;m<2**K;m++){
  const v=s.filter((_,i)=>i===0||i===s.length-1||(m>>(i-1)&1));
  let a=1;for(const p of extra)a*=p-new Set(v.map(x=>x%p)).size;
  n+=(m.toString(2).replaceAll("0","").length%2?-1:1)*a;
 }return n;
}

for(let k=1;k<=3;k++){
 let max=0,n=0;
 for(let v=0;v<H[k-1].length;v++)if(H[k-1][v]){
  let x=v,s=0;for(let j=0;j<k;j++){s+=x%21;x=Math.floor(x/21);}
  if(s>max){max=s;n=0;}if(s===max)n+=H[k-1][v];
 }
 if(max!==[20,23,29][k-1]||n!==[12,2,1][k-1])throw Error("old window");
}
const words=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
for(const w of words){
 const S=[0];for(const g of w)S.push(S.at(-1)+1+(+g));
 for(const p of [3,5,7,11,13,17,19,23,29,31,37])
  if(new Set(S.map(x=>x%p)).size===p)throw Error("missing marked start class");
}
for(const ext of [[29],[29,31],[29,31,37]]){
 const h=Array(80).fill(0),patterns=[];
 let max=0;
 for(let k=1;k<=ext.length+2;k++)for(let r=0;r<H[k-1].length;r++){
  const m=H[k-1][r];if(!m)continue;
  let x=r;const S=[0];for(let i=0;i<k;i++){S.push(S.at(-1)+x%21);x=Math.floor(x/21);}
  const c=countF(S,ext),d=S.at(-1);
  if(c<0)throw Error("negative");
  if(c){
   h[d]+=m*c;
   if(d>=max){if(d>max){max=d;patterns.length=0;}patterns.push([S,m,c]);}
  }
 }
 const N=h.reduce((a,b)=>a+b,0),len=h.reduce((a,b,i)=>a+i*b,0);
 if(N!==36495360*ext.reduce((a,b)=>a*(b-1),1)||len!==Q*ext.reduce((a,b)=>a*b,1))throw Error("hist");
 if(max!==[23,29,33][ext.length-1]||h[max]!==[2,2,24][ext.length-1])throw Error("wrong maximum");
 console.log({ext,N,len,max,n:h[max],patterns,top:h.map((z,i)=>[i,z]).filter(([i,z])=>i>=max-5&&z)});
}

```
