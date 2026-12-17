# Exactly when two Mondrian valuation deletions touch

The [two-deletion rounding law](https://github.com/eliottcassidy2000/math/blob/659f81e75d0c653e77940661b19f1e9e4d9b0ed3/research/mondrian-prime-frontier-two-deletion-rounding-law.md) explains what happens when exact horizontal valuation one removes two marks. Here is a necessary and sufficient test at **every** positive valuation depth and its complete prime classification.

Work in units of 24 in the 24-tile primitive layout. Fix p>24 prime and k≥1. On the two least-gap lines `672a−275b=±1`, mark p^k|a; the vertical multiplier is then automatically a p-unit. The shorter-side marks alternate in a circle of period T=184800p^k, because each sign contributes one residue. The exact valuation k removes just the two marks with p^(k+1)|a in a larger period pT. Distinctness is automatic: the positive-sign mark is 672a−1, and the negative-sign mark is 672a.

Let d be the least positive residue of 2/(672p^(k+1)) modulo 275. In the larger period the forward short-side distance from the deleted negative-sign mark to the deleted positive-sign mark is
`Δ=672p^(k+1)d−1`. Indeed, the scaled horizontal multipliers a/p^(k+1) of the two deleted marks are the residues solving 672p^(k+1)·(a/p^(k+1))=±1 mod 275. Their directed difference is d, and the positive-sign mark is one below 672a. Similarly the reverse distance is `672p^(k+1)(275−d)+1`.

In the two-sign alternating word, an opposite-sign mark is the next mark in that direction exactly when its distance is <T. Thus the deletions are neighbors iff **p·min(d,275−d)<275**. The difference of one does not affect the inequality since p does not divide 275 and both comparisons are between integers. This is a phase test; the density is the same in either case.

The classification is finite: all p>275 fail, and for smaller p it suffices to run k through the order of p modulo 275. The complete list is:

| Prime | Period in k | Adjacent k modulo the period |
|---:|---:|:---|
|29|10|4, 9|
|31|5|1, 3|
|41|10|3, 7|
|47|20|1, 10|
|61|10|8|
|67|20|10|
|127|20|13|
|163|20|5|
|179|10|6|

At valuation one, **31 and 47 are the only adjacent cases**. The 29-mark is separated at valuation one but first adjacent at valuation four. All k not listed, and all other primes p>24, give two isolated deletions, hence the source multiset with two merged gaps of length T. Adjacent deletions merge three elementary gaps into one instead. This classifies the rounding phase of the minimum-gap families; it does not prove the finite budget at which they take over.

The proof combines the [named CRT direction law](https://github.com/eliottcassidy2000/math/blob/d159926b765db6fbe729b25f6266506ed5a0427c/research/mondrian-24-two-sided-rounding-gap-uniform-crt-law.md), [pointwise removal of a prime-power mark](https://github.com/eliottcassidy2000/math/blob/1a3f5215f1c7fc27dbbcfb950efa168c44f96787/research/mondrian-valuation-stripping-exact-stationary-law.md) and the distinction between a surviving density and ordered forced positions from the [Gilbreath switch budgets](https://github.com/eliottcassidy2000/math/blob/24c87d67649a0800d4c92dbd7fc1bc645e2f74d0/research/gilbreath-two-offset-wheel-sharp-switch-budgets.md). Replay below sorts the actual marks independently of the modular-distance prediction.

```js
const mod=(x,m=275)=>(x%m+m)%m;
function inv(x){for(let j=1;j<275;j++)if(x*j%275===1)return j;throw Error(x)}
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1}
const got={};
for(let p=29;p<275;p++)if(prime(p)){
 let good=[],k=0,pow=1n;
 do{
   k++;pow*=BigInt(p);
   const B=672n*pow,len=275n*BigInt(p),L=B*len;
   let marks=[];
   for(const s of [-1,1]){
     const r=mod(s*inv(Number(B%275n)));
     for(let j=0;j<p;j++){
       const a=r+275*j;
       marks.push([B*BigInt(a)-BigInt(s===1),a%p===0])
     }
   }
   marks.sort((a,b)=>a[0]<b[0]?-1:1);
   const actual=marks.some((a,i)=>a[1]&&marks[(i+1)%marks.length][1]);
   const d=mod(2*inv(Number((B*BigInt(p))%275n)));
   const theory=p*d<275||p*(275-d)<275;
   if(actual!==theory||marks.filter(x=>x[1]).length!==2)throw Error([p,k]);
   if(theory)good.push(k);
 }while(pow%275n!==1n);
 if(good.length)got[p]=[k,good];
}
const expected={29:[10,[4,9]],31:[5,[1,3]],41:[10,[3,7]],47:[20,[1,10]],61:[10,[8]],67:[20,[10]],127:[20,[13]],163:[20,[5]],179:[10,[6]]};
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
```
