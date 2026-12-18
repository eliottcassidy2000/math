# Eight distinct slots: effective radix 1249/3

The [sparse-gap construction](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) had radix 108 for eight distinct slots. Changing only the moment fiber to (S,Q)=(144,3792) yields **756 distinct tetrahedral totals between 18339 and 20831 with largest gap six**. The effective radix is 1+2492/6=1249/3. This is a witness, not a global optimum.

For every M one obtains an interval of length at least M with 8 log_(1249/3)(M)+O(1) distinct indices, fixed first and second moments within the interval, and total index O(M^(1/3)). The seed can come from the old distinct consecutive 13-bank. At width L (difference of endpoints), scale the new block by s=floor(((L+1)/6)^(1/3)), so the scaled gaps are ≤L+1. Translating the block changes all its outputs by a common shift because both moments are fixed. Choose translations just large enough to put each entire block above all preceding indices. Each block's largest index is O(sum of all scales up to that block), hence O(its own scale), since L grows geometrically. Summing these bounds over blocks gives total index O(M^(1/3)). The recurrence L→L+2492s³ incurs summable relative loss O(L^(-1/3)), giving the stated slot count. Every x is at least 2 by translating if needed; the actual tetrahedral index is x−1. This does not close a fixed distinct-slot bound or five-term Pollock.

Exact replay:
```js
let D=new Set;
function go(a,n,s,q,c){
 if(!n){if(!s&&!q)D.add((c-144)/6);return;}
 if(n*q<s*s)return;
 for(let x=a;n*x+n*(n-1)/2<=s&&x*x<=q;x++)
  go(x+1,n-1,s-x,q-x*x,c+x**3);
}
go(1,8,144,3792,0);
let d=[...D].filter(x=>18339<=x&&x<=20831).sort((a,b)=>a-b);
if(D.size!==1103||d.length!==756||d[0]!==18339||d.at(-1)!==20831||
 Math.max(...d.slice(1).map((x,i)=>x-d[i]))!==6)throw Error("fiber");
```
