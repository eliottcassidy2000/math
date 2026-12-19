# All fixed comparison-fault budgets for the width-three alternative return

In [Parmenides's width-three alternative-return test](https://github.com/eliottcassidy2000/abstract-structures/blob/83dc94c183e691b4ceb0dfdb73e57c7ad84caaa2/abstract-concepts/gilbreath-binary-wall-alternative-return-parity-and-noisy-budget.md), decide whether (trigger, lag)=(0,3) or (1,1) gives a return. The public synthetic bulk has eight states, five accepting. The available comparisons are six nonzero linear forms in three dimensions; the seventh nonzero form is absent. Each available form can be reported at arbitrarily many distinct physical comparison pairs. These are independent faults on the returned *comparisons*, not [faults on raw wall cells](https://github.com/eliottcassidy2000/math/blob/fc3544f461842829ce0e8c94188193a98e0b22c7/research/heraclitus-gilbreath-width-three-raw-wall-fault-budget.md).

**Exact fixed budget.** Put d=2f+e+1 for f wrong and e flagged erased reports. The minimum number of fixed comparisons is 3 if d=1 and **2d** if d≥2. All optimum multiplicities for d≥2 have this simple form: pair the six available forms by translation by the missing form. Give both forms in pair i the multiplicity x_i, where the x_i are nonnegative integers with sum d and each x_i≤floor(d/2). There are no other optima.

**Adaptive check.** With no erasures the exact adaptive budgets at f=0,1,…,7 are **3,5,8,11,14,17,20,23** by the minimax replay below. Flagged erasures add exactly e in these checked cases: erase the first e for the lower bound, and replace each erased query by a later comparison of the same form for the upper bound. The general adaptive budget beyond f=7 is not claimed.

## Why the paired fixed bank is forced

Translation by any nonzero difference x cannot preserve the odd accepted set, because a translation by x pairs off the whole three-dimensional cube. Thus for every x≠0 at least one opposite-class pair has difference x. A fixed linear read bank is valid exactly when its response word on each x≠0 has Hamming weight ≥d: distance d corrects the stated mixed faults, and at distance ≤2f+e an adversary can erase some differences and split the rest between wrong responses.

Let q be the missing form. The four differences x with q(x)=1 form an affine plane. Any available form takes value one on exactly two of these four differences, so a bank of N comparisons has total weight 2N over the four. Each must be at least d, giving N≥2d. At equality all four weights are d.

On this affine plane the two forms in each pair {ℓ,ℓ+q} take opposite values. For the three pairs, the three resulting nonconstant sign characters are distinct characters of the plane's translation space up to signs; they are orthogonal to each other and to the constant. Thus all four weights are equal only if both multiplicities in each pair are equal. With multiplicity x_i in pair i, every difference in the affine plane sees exactly Σx_i=d. On the other three nonzero differences (where q(x)=0), one pair vanishes and the other two each give ones twice, so all three other weights are ≥d exactly if 2(d−x_i)≥d for each i. Such triples exist for every d≥2: at d=2k take (k,k,0), and at d=2k+1, k≥1, take (k,k,1). At d=1 the read bank must be injective and needs at least three independent forms; three available basis forms suffice.

In particular with one wrong and one erased comparison the fixed optimum is eight: possible unordered multiplicity types are (2,2,0) and (2,1,1). This result assumes an already-binary bulk; it does not establish cooling of real prime gaps.

## Exact adaptive replay

The hypothesis masks represent exact numbers of lies already spent. Each possible comparison answer removes mismatches from their current tier and moves them to the next tier, truncating the tiers above f. The recursion grants a win only if every possible branch leads to one classification.

```js
const Qs=[170,204,102,240,90,60],accept=31;
function adaptive(f){
 const mem=new Map();
 function win(A,d){
  const U=A.reduce((a,b)=>a|b,0);
  if(!(U&accept)||!(U&(255^accept)))return true;
  if(!d)return false;const k=A.join(',')+';'+d;if(mem.has(k))return mem.get(k);
  const ok=Qs.some(Q=>[Q,255^Q].every(M=>win(A.map((a,i)=>(a&M)|(i?A[i-1]&(255^M):0)),d-1)));
  mem.set(k,ok);return ok;
 }
 for(let d=0;d<=4*f+3;d++)if(win([255,...Array(f).fill(0)],d))return d;
}
console.log(Array.from({length:8},(_,f)=>adaptive(f)));
```
