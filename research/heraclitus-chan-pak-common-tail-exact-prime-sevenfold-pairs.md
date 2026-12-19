# Exact reversal budgets for common-tail prime and sevenfold partners

[Littlewood](https://github.com/eliottcassidy2000/math/blob/0efb5698ebadbceed4c0175d75e8c31751abd794/research/littlewood-chan-pak-exact-reversed-star-prime-sevenfold-pairs.md) independently found all 53 primes p≤1000 for which p and 7p occur in the common-tail construction; [Weil](https://github.com/eliottcassidy2000/math/blob/7b8b4242e10c0c7260598b19b9c5229177e3d181/research/weil-chan-pak-one-tail-exact-sevenfold-partners.md) proved that changing the prefix is necessary. The new census records the complete reversal budgets on each side, not just whether a pair occurs.

For a normalized word (starts at 1, ends at 0), its number of ones is the number of backward arcs in its common-tail presentation. Every arc so marked is inside the strong core. Leading zeros and trailing ones can only add source or sink singleton components; padding with such inactive vertices is not counted as increasing an effective mark budget. The [binary count formula](https://github.com/eliottcassidy2000/math/blob/caf8e59fe282c4d955cb61505a3b1c969b1d47ec/research/heraclitus-chan-pak-common-tail-binary-count-and-31.md) bounds length by 2+floor(log₂(H−1)), so checking words through length 14 exhausts every budget profile below H=7000, not just one minimizing word.

## Outcomes

- For **19 of 53** prime pairs the two sides have no common effective mark budget. The other 34 have smallest common budgets distributed as 3:2, 4:10, 5:13, 6:4, 7:3, 8:2.
- For exactly three primes, **491, 521, 739**, the sevenfold partner uses fewer marks at its optimum: 4 versus 5 in each case. For example 491 uses `1001101100` and 3437 uses `1000000110100`.
- For **257→1799**, the minima are 1→5; for **383→2681**, 2→6. These attain the largest increase in this finite census. For the first pair 31→217 the minima are 3→4, with no common effective budget.
- These are optimization statements in the common-tail family, not lower bounds for arbitrary tournaments. The independent three-reversal theorem gives a global bound for 31, but it does not give one for 217 or the other partners here.

## Replay

```js
const D=new Map();for(let n=2;n<=14;n++)for(let s=0;s<1<<(n-2);s++){
 const w=((1<<(n-1))|s<<1).toString(2);let P=0,e=0,H=1;
 for(const v of w){const b=+v;if(!b)H+=P+e;P=2*P+b;e=b;}
 if(H>7000)continue;const m=w.replaceAll("0","").length,d=D.get(H)??new Set();d.add(m);D.set(H,d);
}
const hist={},same={},fewer=[];
function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
for(let p=2;p<=1000;p++)if(prime(p)&&D.has(p)&&D.has(7*p)){
 let a=D.get(p),b=D.get(7*p),i=Math.min(...a),j=Math.min(...b),key=i+":"+j;
 hist[key]=(hist[key]||0)+1;
 let m=Math.min(...[...a].filter(k=>b.has(k))), q=isFinite(m)?m:"none";same[q]=(same[q]||0)+1;
 if(j<i)fewer.push(p);
}
if(same.none!==19||Object.values(hist).reduce((a,b)=>a+b,0)!==53||fewer.join()!=="491,521,739")throw Error("census");
console.log({hist,same,fewer});
```
