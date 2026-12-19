# Ten all-prime positions can hide the apex through the sixth gap moment

The [sharp synthetic width bound](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) says width ten is first possible not just for moment order three, but for orders four, five and six as well. Here are **actual primes in both rows** attaining that same width for each of these higher orders. All pairs start at 2,3 and have a common terminal prime within the pair. Their gap moments from zero through the named order agree exactly; all signed comparisons and all parity cells agree; their ordinary absolute-difference apices are 1 and 3. Neither row in any pair is consecutive.

## Moments 0 through 4

```
2, 3, 41, 523, 571, 653, 1229, 1319, 1621, 1693  -> 3
2, 3, 41, 523, 569, 661, 1217, 1327, 1619, 1693  -> 1
Gap change: 0, 0, 0, -2, 10, -20, 20, -10, 2
Signs: +++++++++ ++-++-+- +--+--+ -++-+- --+-- ++-- -+- -- -
```

## Moments 0 through 5

```
2, 3, 263, 823, 829, 1303, 1409, 1889, 2267, 2797  -> 1
2, 3, 263, 821, 839, 1283, 1429, 1879, 2269, 2797  -> 3
Gap change: 0, 0, -2, 12, -30, 40, -30, 12, -2
Signs: +++++++++ ++-+-+-+ ++--+-+ +-+-+- --++- +-+- -++ -+ +
```

## Moments 0 through 6

```
2, 3, 43, 61, 521, 619, 1259, 1307, 1453, 1811  -> 1
2, 3, 41, 73, 491, 659, 1229, 1319, 1451, 1811  -> 3
Gap change: 0, -2, 14, -42, 70, -70, 42, -14, 2
Signs: +++++++++ +-+-+-++ -+-++-+ +-+-+- --++- +-+- ++- +- -
```

Signs are the signs of right minus left, read on successive rows from the top toward the apex; `0` would denote a tie. Every displayed prime was independently trial-divided up to its square root. Every signed and parity cell was checked via direct folding. The gap change is an even multiple of a shifted finite difference of order m+1, so its moments 0,…,m vanish by finite-difference cancellation. The same equality was also checked as an exact integer sum. These witnesses attain the synthetic lower bound for valuation disagreement mod 4; they say nothing about an earlier terminal height minimum. Since none preserves the entire sequence of consecutive primes, none is a Gilbreath counterexample.

Short verification in JavaScript (call with the displayed rows and m):
```javascript
function verify(a,b,m){
 const prime=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;};
 if(![...a,...b].every(prime)||a.at(-1)!==b.at(-1))throw Error("prime or terminal");
 const d=a.slice(1).map((v,i)=>(b[i+1]-b[i])-(v-a[i]));
 for(let r=0;r<=m;r++)if(d.reduce((s,v,i)=>s+BigInt(v)*BigInt(i)**BigInt(r),0n)!==0n)
     throw Error("moment");
 while(a.length>1){
   if(a.some((x,i)=>(x-b[i])%2))throw Error("parity");
   const A=a.slice(1).map((x,i)=>x-a[i]),B=b.slice(1).map((x,i)=>x-b[i]);
   if(A.some((x,i)=>Math.sign(x)!==Math.sign(B[i])))throw Error("sign");
   a=A.map(Math.abs);b=B.map(Math.abs);
 }
 if(!((a[0]===1&&b[0]===3)||(a[0]===3&&b[0]===1)))throw Error("apex");
 return [a[0],b[0]];
}
```
