# Twelve reads cover 136 scales for class, 134 for location

Extend the [three-length recurrence through eleven reads](https://github.com/eliottcassidy2000/math/blob/1aaf657b36b3a79f18c96ce3da84bf42d81dbb4eac71/research/collatz-threshold-parity-first-gap-and-three-copy-logarithmic-crop.md) on alternating consecutive Collatz merger orders. With one wrong binary answer, the following capacities count boards in pairs (G scales):

| depth | class capacity (scales) | full location capacity (scales) |
|---:|---:|---:|
| 9 | 21 | 20 |
| 10 | 39 | 38 |
| 11 | 73 | 71 |
| 12 | 136 | 134 |

Thus at G=135 and 136 the class takes twelve reads while the exact board takes thirteen. The sharp capacities depend only on the abstract threshold game. They apply on each exceptional rail where three distinct literal cells per threshold are supplied by the [factored threshold construction and majority cache](https://github.com/eliottcassidy2000/math/blob/1a8e901fd655b2e12a32cbbb1c161fad009aeb3f/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md). No density-one locator is assumed.

## State, exactness, and upper bound on the gap

An honest interval with a candidates to its left already owing one lie, b honest candidates, and c to its right already owing one lie forms three adjacent blocks. A threshold at or left of the honest block may produce an honest-empty child with q surviving left candidates and the b former honest candidates, all now owing one lie. The two blocks have a gap of a−q. In the class game, the number of runs in the remaining noiseless order is q+b minus one exactly when q>0 and the gap is odd (the two touching labels in the compressed order then agree). Full location counts candidates instead. If a threshold leaves any honest candidate, keep just the three new lengths. Reflection exchanges a and c and at most renames the two classes.

For pruning, with d queries left, the b honest candidates each supply d+1 possible transcripts and the others one. A class leaf with an honest candidate cannot contain another candidate because those candidates would be adjacent somewhere in its contiguous surviving interval and have opposite class. A leaf with no honest candidate contains at most two viable boards, one per surviving interval. Thus at least b+ceil((db+a+c)/2) leaves are required. Full location uses the ordinary weight (d+1)b+a+c. These bounds can be used on padded transcripts; they never remove a feasible branch. The recurrence then checks every nonconstant threshold and both reports.

This also proves a general one-read gap bound: a class decoder's ambiguous output leaf has exactly two boards and both have spent their lie. One additional truthful threshold distinguishes them. The [more general residual-lie bound](https://github.com/eliottcassidy2000/math/blob/4bbe0657a36d7a73728cecc1c1ab6c48204763f4/research/collatz-threshold-class-leaf-residual-lie-mass.md) extends that idea beyond one lie.

## Exact replay

```js
function engine(clazz,N) {
 const memo=new Map(),base=N+1,orders=[];
 for(let n=2;n<=N;n++)orders[n]=Array.from({length:n-1},(_,i)=>i+1).sort((a,b)=>Math.abs(2*a-n)-Math.abs(2*b-n));
 function good(a,b,c,d){
  if(a>c)[a,c]=[c,a];
  const n=a+b+c;if(n<=1)return true;if(!d)return false;
  if((clazz?b+Math.ceil((d*b+a+c)/2):(d+1)*b+a+c)>2**d)return false;
  const key=((d*base+a)*base+b)*base+c;if(memo.has(key))return memo.get(key);
  function lower(a,b,c,q){
    if(q<=a){const runs=q+b-(clazz&&q>0&&((a-q)&1)?1:0);return runs<=2**(d-1);}
    const h=Math.min(b,q-a),r=b-h+Math.max(0,q-a-b);
    return good(a,h,r,d-1);
  }
  let ok=false;
  for(const q of orders[n])if(lower(a,b,c,q)&&lower(c,b,a,n-q)){ok=true;break;}
  memo.set(key,ok);return ok;
 }
 const ans=[]; for(let d=9;d<=12;d++){let l=1,r=N/2;while(l<r){let n=(l+r+1)>>1;if(good(0,2*n,0,d))l=n;else r=n-1;}ans.push(l);}
 return {ans,states:memo.size};
}
const a=engine(true,420).ans,b=engine(false,420).ans
if(String(a)!=="21,39,73,136"||String(b)!=="20,38,71,134")throw Error("capacity")
```

The binary search uses monotonicity under restricting to a consecutive set of boards, which preserves alternation and can only help. At 135 and 136 scales, appending one threshold to a twelve-read class decoder gives the full-location upper bound of thirteen.
