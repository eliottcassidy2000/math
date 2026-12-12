# A Poisson frontier between whole-arm immunity and deficit mixing

Combine the [whole-arm erasure criterion](https://github.com/eliottcassidy2000/math/commit/be80900c84c57e6bc0b7dd727521bac946fcf953) with the [conditional deficit law](decagon_random_seam_deficit_capacity_independence_20261212.md). This treats deletion of entire arms (with source and capacity both removed), not deletion of an eligible offer while holding its source fixed.

## Exact immunity for arbitrary directed-map bias

For each seam vertex v let a_v,b_v be the probabilities of the two arrows entering v, marginalizing over the irrelevant mark. A bank is immune to every even deletion iff **no target vertex receives both arrow types**. Indeed, the opposite offer edge e can be erased and then demanded iff both of its endpoints retain arrows pointing to the third vertex. Such a pair of arrows witnesses failure by deleting every other arm. Conversely absence of every such pair precludes a deficient even bank by the transfer law. Hence the exact iid immunity probability for even m is

    m! [z^m] product_v (exp(a_v z) + exp(b_v z) − 1).

For each destination either the group is empty or it uses exactly one incoming type. The exponential product assigns the labeled positions. At uniform arrow masses this gives the known (8·3^m−12·2^m+6)/6^m. The expression retains arbitrary edge and direction bias.

## Rare reversals of a deleting-immune cycle

Fix a coherent forward three-cycle with all three offer edges having positive iid probabilities p_e. With m arms let a sampled edge e be reversed independently with probability eps_e(m), with m eps_e(m)→lambda_e≥0. Set x_e=p_e lambda_e and Lambda=sum_e x_e. The probability of whole-arm immunity tends to

    I = exp(−Lambda).

No reversals always gives immunity. If every forward type is present, any reversal shares its destination with the forward type that already enters that vertex, breaking immunity. The probability a forward type is missing is at most sum_e (1−p_e(1−eps_e))^m, exponentially small. Thus the probability of no reversals, (1−sum_e p_e eps_e)^m, has the same limit.

Now measure mixing by total variation between the joint law of (capacities, deficit) and the same capacity distribution with an independent uniform four-state deficit. Conditional on capacities N, the nonzero character indexed by the edge e in its kernel has absolute coefficient

    A_e(N) = product_{j≠e} (1−2eps_j)^(N_j)

for all sufficiently large m. The signs translate the four states without changing total variation. Fourier inversion on the four-state group gives conditional distance max(max_e A_e/2, (sum_e A_e)/4). Use N_j/m→p_j and bounded convergence to get the exact limiting joint distance

    max( (1/2) max_e exp(−2(Lambda−x_e)),
         (1/4) sum_e exp(−2(Lambda−x_e)) ).

At fixed total expected reversal count Lambda, Jensen's inequality on the second term gives a lower bound (3/4)exp(−4Lambda/3), attained by x_e=Lambda/3 on all edges. Thus the **sharp balanced Poisson tradeoff** is

    best mixing TV = (3/4) I^(4/3).

In particular high whole-arm immunity and near-uniform deficit conditional on available capacities cannot both be forced by such independent rare reversals. Global random reversal of the whole source cycle is a different, correlated policy, not included in this frontier. This is a law for the decagon transfer model, not prime-gap behavior.


## Correlation helps at perfect immunity, but cannot make the deficit uniform

Suppose now that the directions may be correlated arbitrarily, but the policy must be immune for every realized bank. Condition on a capacity vector with all three edges occupied. The supported arrows have indegree at most one at each destination. Since all three edges occur, the support consists of one direction on each edge and must be one of the two cycles. If all three capacities are even, either orientation gives deficit zero, hence conditional TV is 3/4. Otherwise the (even total) capacity parity has two odd entries, and the two cycles give distinct deficits: they differ by the XOR of those two edge vectors. The best conditional TV is then 1/2, attained by choosing the two cycles with equal probability. This proves a sharp correlated lower bound, not merely the independent rare-noise statement.

For iid edges of fixed positive probabilities and even m tending to infinity, monochromatic or missing-edge banks have vanishing probability; the parity of the three capacities is asymptotically uniform on its four even-total states (the three nonconstant Fourier coefficients are powers of numbers strictly between −1 and 1). Thus the best asymptotic TV at *perfect* whole-arm immunity among arbitrary correlated orientation policies is **9/16**, attained by one global fair choice of forward or reverse cycle. The independent Poisson frontier above instead starts at 3/4 when Lambda=0.

## Exact finite check of the exponential generating function

The replay compares the coefficient expansion with independently enumerated directed count vectors and exact multinomial weights, including unequal and zero arrow probabilities.

```js
console.log((()=>{

const arrows=[[0,1],[1,0],[1,2],[2,1],[2,0],[0,2]];
function multinomialImmunity(m,w){
 const fact=[1n];for(let j=0;j<m;j++)fact.push(fact.at(-1)*BigInt(j+1));
 const w0=w.map(BigInt);let exact=0n;
 function go(i,left,C,term,f){
  if(i===6){if(left||[0,1,2].some(v=>arrows.filter((a,j)=>a[1]===v&&C[j]>0).length>1))return;exact+=term*(fact[m]/f);return;}
  for(let k=0;k<=left;k++)go(i+1,left-k,[...C,k],term*w0[i]**BigInt(k),f*fact[k]);
 }
 go(0,m,[],1n,1n);
 const T=[0,1,2].map(v=>arrows.flatMap((a,i)=>a[1]===v?[w0[i]]:[]));
 let spectral=0n;function exp(j,rate,sign){if(j===3){spectral+=sign*rate**BigInt(m);return;}const [a,b]=T[j];exp(j+1,rate+a,sign);exp(j+1,rate+b,sign);exp(j+1,rate,-sign);}
 exp(0,0n,1n);if(spectral!==exact)throw Error("EGF disagreement");return String(exact);
}
return [[1,1,1,1,1,1],[7,1,5,2,3,2],[13,0,5,0,2,1]].flatMap(w=>[2,4,6,8,10].map(m=>[m,w,multinomialImmunity(m,w)]));

})());
```
