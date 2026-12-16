# Eleven wheels support exactly 66 two-witness crown pairs

In the disjoint-tile crown compiler, **eleven wheels support at most 66 matched pairs with two directed witnesses each way**. The small Witt design S(4,5,11) attains 66. Every extremal bank, up to complementing every cut, has all row words of weight five and consists of a Steiner S(4,5,11). Thus the exact prime budget is eleven for every crown size from 37 through 66, extending the [ten-wheel capacity 36](https://github.com/eliottcassidy2000/math/blob/f8c63ba6f8b429c8b084ce8a9f2f938aa7e8f7bb/research/gilbreath-crown-two-witnesses-ten-wheel-exact-witt-capacity.md). These are compiler budgets, not statements about arbitrary wheel layouts.

## Move both sets of shadows to adjacent ranks

For each binary row use its support F. The code requirement says |F−G|≥2 and |G−F|≥2 for distinct rows. In particular all immediate lower shadows F−{f}, over every support and every point f∈F, form one antichain, with no duplicates. If F−{f}⊂G−{g}, then F−G has size at most one, contrary to the requirement.

Partition row supports into x with weights at most five and y with weights at least six. Take the immediate shadows of the low rows, and move them **up** to all enclosing 4-sets, a family A. Take the immediate shadows of the high rows and move them **down** to all contained 5-sets, a family B. No member of A can be contained in any member of B: the two original shadows would then be comparable in the same direction.

Counting random maximal chains gives |A|≥5x and |B|≥6y. For the first inequality each low row of weight w contributes w/binom(11,w−1) disjoint chain events; on each such event the chain's 4-set is in A. This probability per row is at least 5/330, strictly larger at w<5 (a row of weight 0 or 1 cannot coexist with any other row). The second inequality follows the same way, using the 5-set of the chain, since w/binom(11,w−1)≥6/462 for w≥6, strictly larger at w>6.

By [Kruskal–Katona](https://www.renyi.hu/~ohkatona/paper_81.pdf), the upper 5-shadow of A has size at least K(5x), where K(m) is the minimum lower 6-shadow of m seven-sets (take complements). This upper shadow is disjoint from B, so
```
K(5x)+6y ≤ 462.
```
Complement all row supports and obtain K(5y)+6x≤462. Also x,y≤66 since their lifted 4-families cannot exceed 330.

## The tiny shadow check

The two inequalities exclude every split of 67. At total 66 they leave only (0,66) or (66,0). The binomial-cascade calculation is:
```js
function C(n,k){
 if(k<0||n<k)return 0;
 let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;
}
function K(m){
 let z=0,max=11;
 for(let k=7;m&&k;k--){
   let n=max;while(C(n,k)>m)n--;
   m-=C(n,k);z+=C(n,k-1);max=n-1;
 }
 return z;
}
function live(n){
 const R=[];
 for(let x=0;x<=n;x++){
   let y=n-x;
   if(x<=66&&y<=66&&K(5*x)+6*y<=462&&K(5*y)+6*x<=462)R.push(x);
 }
 return R;
}
if(String(live(66))!=="0,66"||live(67).length)throw Error([live(66),live(67)]);
```
A larger family would contain a 67-row subfamily. At equality orient by complement so all 66 supports have weight at most five. The chain count would exceed all 330 possible 4-sets if any row were smaller than five. Therefore all supports have size five and their 330 distinct immediate shadows are all 4-sets: the Steiner property. Conversely the small Witt design provides exactly these 66 rows, and any subfamily retains its two witnesses. This rigidity excludes mixed weights at the optimum rather than assuming a constant-weight bank.

## Twelve wheels: the large Witt design is forced too

Puncture one coordinate after splitting its rows by the bit there. Both shortened banks have at most 66 rows, hence the twelve-wheel capacity is at most 132. The [12-point Witt design S(5,6,12)](https://aeb.win.tue.nl/2WF02/Witt.pdf#page=6) has 132 blocks, and distinct blocks share at most four points, so it attains the bound. The exact budget is twelve for every crown size from 67 through 132.

Every extremum is uniform, not just the Witt construction. At 132 both shortened sides at **every** coordinate are extremal 11-wheel banks and have uniform weight five or six. Thus original rows have weight five, six, or seven. If a row F has weight five, at every coordinate outside F the bit-zero side must consist of 66 original weight-five rows (its shortened weight is five, witnessed by F). No original weight-five row can lie in the bit-one side at any coordinate, because a shortened extremum has weight at least five. Hence all weight-five rows avoid all seven coordinates outside F, leaving only one such row, a contradiction. By global complement there is also no weight-seven row. All rows have weight six. Their immediate lower shadows are disjoint and number 132·6=792=binom(12,5), so every 5-set has its unique owner. This is exactly the large Steiner design condition.
