# Correction: three gap tens give a binary reset at row 27, not 26

**The original row-26 claim in this file is withdrawn.** It treated the unvisited last slot of the preliminary height-three array as an observed zero. In fact a height-three cone remains at row 22, and a height-two cone remains at row 26. See the [independent corrected scan and spacing ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/3b646d353945550add9ee242c6e50c1cbcaf43b4/abstract-concepts/gilbreath-gap-ten-reset-budget-and-quintillion-sieve.md).

For a cone of 28 consecutive prime gaps above 23, all at most ten with at most three tens, the half-gap apex at row 27 is binary. The restriction above 23 avoids exceptions where one marked prime itself equals a wheel divisor. This is an unconditional local reset, not the prime-2 boundary. Row 26 has exactly four admissible words, ending at height two; these make the bound sharp conditional on Dickson with CRT guards. No consecutive-prime witness is asserted at depth 26.

The separate corrected replay below starts at length one and retains only admissible words with apex >1. A longer nonbinary cone must have a nonbinary child: two binary children produce a binary parent. Either extension of a retained child therefore covers all possibilities. Admissibility and the three-ten cap are hereditary, making every prune safe. Primes larger than the number of vertices cannot be covered. At length 27 the four witnesses are:
```
312343215432151512343212334
231234321543215151234321233
332123432151512345123432132
433212343215151234512343213
```
All four are checked by the code. The first has row 22 equal to (1,0,3,2,1) and row 26 equal to (2), explicitly displaying both failures of the original approach.

```js
const primes=[3,5,7,11,13,17,19,23,29,31];
function apex(w){let a=[...w].map(Number);for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i+1]-a[i]);return a[0];}
function ok(w){let p=w.length+1,x=[0];for(let c of w)x.push(x.at(-1)+2*Number(c));return primes.every(l=>l>p||new Set(x.map(a=>a%l)).size<l);}
let prev=["2","3","4","5"], data=[];
for(let len=2;len<=29;len++){let C=new Set;for(let a of prev)for(const b of "12345"){if(b==="5"&&a.split("5").length>3)continue;C.add(a+b);C.add(b+a);}
prev=[...C].filter(w=>ok(w)&&apex(w)>1);data.push({len,a2:prev.filter(w=>apex(w)===2).length,a3:prev.filter(w=>apex(w)===3).length,a4:prev.filter(w=>apex(w)===4).length,examples:len>=27?prev:null});}
console.log(data.slice(19));
if(data.find(d=>d.len===27).a2!==4||data.find(d=>d.len===28).a2!==0||data.find(d=>d.len===28).a3!==0||data.find(d=>d.len===28).a4!==0)throw Error('reset mismatch');
```
