# Bounded gaps are enough: effective radices 69.5 and 108

We can use much more of a moment fiber than its longest consecutive run. The [interval-overlap recurrence](https://github.com/eliottcassidy2000/math/blob/42f61a2e34e85bfa843376085c9f025716d2be22/research/pollock-variable-scale-fifteen-digit-bank-and-distinct-thirteen.md) extends from consecutive digits to a sorted set with largest gap at most g. If its smallest and largest outputs differ by W, its effective radix is 1+W/g.

The seven-slot fiber (S,Q)=(91,1629) has a gap-at-most-12 chain from 5164 to 5986, so its radix is 69.5. The eight-slot distinct fiber (124,2730) has a gap-at-most-9 chain from 11219 to 12182, giving radix 108. These are existence witnesses, not claims of optimality. The same fibers previously used only radix 15 and 13 respectively.

Once a current interval has length L≥g, scale the next block by floor((L/g)^(1/3)). Every pair of successive shifted intervals overlaps or is adjacent. The new length is L+W floor((L/g)^(1/3))³, hence asymptotic to multiplication by 1+W/g. As in the previous recurrence, the relative loss is O(L^(-1/3)), summable along geometrically increasing lengths. The initial interval of length at least g is already provided by the earlier consecutive block on the same fiber (15 or 13). The slot bounds are therefore 7 log_(69.5) M+O(1) or 8 log_(108) M+O(1), with the same optimal cube-root total-index order. In the distinct case translate a scaled block beyond the previous maximum; the change in its cubic total is constant across the choices, and the cumulative scales remain geometric. All moments are fixed across choices in each final interval. This remains a growing-slot theorem, not the five-term conjecture.

Exact replay: enumerate the sorted positive index lists with the named two moments and retain the outputs in the specified interval. A sorted chain is certified by checking the endpoints and every consecutive gap.
```js
function check(k,S,Q,g,lo,hi,distinct){
 const out=new Set;
 function go(a,n,s,q,c){
  if(!n){if(!s&&!q){const j=(c-S)/6;if(j>=lo&&j<=hi)out.add(j);}return;}
  if(q*n<s*s)return;
  for(let x=a;x*n<=s&&x*x<=q;x++)go(x+(distinct?1:0),n-1,s-x,q-x*x,c+x**3);
 }
 go(1,k,S,Q,0);
 const a=[...out].sort((x,y)=>x-y);
 if(a[0]!==lo||a.at(-1)!==hi||a.some((x,i)=>i&&x-a[i-1]>g))throw Error([k,S,Q]);
 return a.length;
}
console.log(check(7,91,1629,12,5164,5986,false),check(8,124,2730,9,11219,12182,true));
```
