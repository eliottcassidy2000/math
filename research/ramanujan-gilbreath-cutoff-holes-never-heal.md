# A Gilbreath collar's first cutoff hole never heals

For the [uncapped collar inversion](https://github.com/eliottcassidy2000/math/blob/80973b4cf8ce0b11442a9ec2c939cbeedae85dae/research/gilbreath-cutoff-collar-antidiagonal-prime-audit.md), the prefix cutoff criterion is also **necessary for the final safe set alone**. The source note distinguishes prefix safety correctly, but its suggestion that a final interval might sometimes heal a failed prefix is false for an *initial* interval. An earlier hole always has a translated descendant. There is even an exact formula for the last unsafe input, independent of the shape of the lower holes.

Take nonnegative integer companions c1,...,cw ordered from the wall outward. Write S_i for the inverse safe set after i folds, starting at S_0={0,1}, with
```
S_i={x≥0 : |x−c_i| ∈ S_(i−1)}.
```
Put R_i=1+Σ_(j≤i)c_j. The maximum of S_i is R_i because its previous maximum always lifts by adding c_i. If there is no index k with c_k>R_(k−1), then S_w=[0,R_w] by the usual cutoff argument. Otherwise let k be the first such index. Then the **rightmost unsafe input within [0,R_w]** is
```
X = Σ_(j≤w)c_j − 2Σ_(j<k)c_j − 2.
```
All X+1,...,R_w are safe, making exactly 2R_(k−1)+1 consecutive safe inputs at the top. At X the final folded half-height is **exactly 2**, not just at least two.

## Proof

Before the first failure the set is [0,R_(k−1)]. At failure its inverse is [c_k−R_(k−1),c_k+R_(k−1)], whose rightmost hole below the maximum is x_k=c_k−R_(k−1)−1≥0. Its image under the kth fold is R_(k−1)+1, and the previous folds subtract their companions successively, leaving 2.

For any later fold with companion c, any old unsafe x≥0 lifts to another unsafe x+c, since |(x+c)−c|=x. Every safe old y>x also lifts to safe y+c. Thus the old rightmost hole shifts right by exactly c, and the length of the safe run above it does not change. The folded value at that translated hole is inherited, hence stays 2. This proves the stated formula and necessity of the prefix criterion. No monotonicity is claimed for the entire safe set.

A small **actual consecutive interior block**, not a prime-2 wall example, is (41,43,47,53). Its half-gaps (1,2,3) give antidiagonal companions (0,1,3): both earlier adjoining half-heights are safe, and the final safe band for a new incoming half-height is [1,5], not [0,5]. The next actual prime is 59 and supplies 3, which is safe. This separates success of one genuine input from safety of every input below the threshold.

## Replay
```js
let checks=0;
for(let w=0;w<=6;w++){
 const C=Array(w).fill(0);
 function step(i){
  if(i<w){for(let x=0;x<=5;x++){C[i]=x;step(i+1)}return;}
  let R=1,k=null;for(const c of C){if(k===null&&c>R)k=R;R+=c;}
  let hole=-1, val=0;
  for(let x=0;x<=R;x++){let y=x;for(let i=w-1;i>=0;i--)y=Math.abs(y-C[i]);
   if(y>1){hole=x;val=y;}}
  if(k===null?hole!==-1:hole!==R-2*k-1||val!==2)throw C.slice();
  checks++;
 }
 step(0);
}
if(checks!==55987)throw Error("case count");
```

The [first-nonzero capped summary](https://github.com/eliottcassidy2000/math/blob/88caa124643925cd98ee9242cccd0b475a973875/research/gilbreath-cap-two-wall-first-nonzero-summary.md) also keeps a first decisive location, but uses a cap on the leaves and refers to actual wall updates. Here the first location is an inverse-fold cutoff failure and persists because the inverse relation always includes the nonnegative translated branch. Compare the archive's [named inverse sections](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/04-computation/experiments/inverse_predecessor_sections_20261005.py): a marked inverse branch carries strictly more information than a folded verdict. This does not prove that an arbitrary-depth actual prime-2 antidiagonal passes the cutoff criterion.
