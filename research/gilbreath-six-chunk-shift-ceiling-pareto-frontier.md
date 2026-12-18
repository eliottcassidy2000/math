# The full shift–ceiling frontier for the six-chunk finite bank

[Euler's left endpoints](https://github.com/eliottcassidy2000/math/blob/87dcda282680ef6539fe4e048b83aeb0e5a7e9a8/research/gilbreath-six-chunk-uncapped-shift-erasure-optima.md) minimize the number of shifts before minimizing the ceiling. The whole tradeoff is explicit, with no constraint on the number of prime labels. Use the fixed 62 surviving words and all their proper veto primes, and demand d+1 distinct primes per word for d erased labels. Each breakpoint is shifts→least ceiling (number of shift sets of that *exact* size attaining the ceiling). Between breakpoints the optimal ceiling stays constant.

0 erasures: 2→5209 (1); 3→173 (1); 4→61 (1); 5→41 (3); 6→31 (2); 7→23 (2); 8→19 (4).

1 erasures: 2→211906789 (1); 3→15959 (1); 4→593 (1); 5→229 (1); 6→83 (1); 7→73 (1); 8→71 (1); 9→53 (3); 10→41 (2); 11→37 (9); 12→31 (10).

2 erasures: 3→15394087 (1); 4→38329 (1); 5→1831 (1); 6→421 (1); 7→271 (2); 8→149 (5); 9→89 (1); 10→73 (1).

3 erasures: 3→1523266429 (1); 4→797897 (1); 5→23887 (1); 6→2293 (2); 7→677 (1); 8→467 (1); 9→383 (2); 10→163 (2); 11→149 (9); 12→97 (2); 13→83 (2); 15→79 (1).

For example, two erasures need 13 shifts at ceiling 73 if restricted to a nine-prime bank, but just **10** shifts at the same ceiling if additional primes are allowed. For three erasures, the best ceiling with arbitrarily many labels is **79**, attained using 15 shifts, whereas a minimum-size 14-prime bank requires a ceiling of 149 [by the exact static scan](https://github.com/eliottcassidy2000/math/blob/3db9de8f3e15a4ebe21ecf85860fb61a913fbaeb/research/gilbreath-six-chunk-two-and-three-erasure-exact-banks.md). At ceiling 149, without the label cap, 11 shifts suffice. This is a finite actual-divisor scan, not a lower bound on prime gaps or an all-nine histogram result.

For a fixed subset of shifts and one word, sort its proper veto primes occurring on those shifts. Its d+1-st prime is the exact necessary ceiling for that word, with +∞ if missing. Take the maximum across words and minimize per shift count. Exact exhaustiveness follows from the factored 992 entries and all 65,535 nonempty shift subsets.

Replay using E,H,P from the [upstream factor-generation prefix](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md):
```js
const rows=E.map(n=>{const S=new Map();
 for(const [j,h] of H.entries()){
  let x=n+h;
  for(const p of P){
   if(p*p>x)break;if(x%p)continue;
   S.set(p,(S.get(p)||0)|(1<<j));
   do{x/=p;}while(x%p===0);
  }
  if(x>1&&x<n+h)S.set(x,(S.get(x)||0)|(1<<j));
 }
 return [...S].sort((a,b)=>a[0]-b[0]);
});
const T=Array.from({length:4},()=>Array.from({length:17},()=>[Infinity,0,0]));
for(let u=1;u<1<<16;u++){
 let s=0;for(let v=u;v;v&=v-1)s++;
 const mx=[0,0,0,0];
 for(const row of rows){
  let k=0;for(const [p,mask] of row)if(mask&u){mx[k]=Math.max(mx[k],p);if(++k===4)break;}
  for(let j=k;j<4;j++)mx[j]=Infinity;
 }
 for(let d=0;d<4;d++){
  const r=T[d][s];if(mx[d]<r[0])T[d][s]=[mx[d],1,u];
  else if(mx[d]===r[0]&&isFinite(mx[d]))r[1]++;
 }
}
console.log(T.map(row=>row.flatMap(([cap,count,u],s)=>isFinite(cap)&&(s===0||row[s-1][0]!==cap)
 ?[[s,cap,count,H.filter((_,i)=>(u>>i)&1)]]:[])));
```
