# A nine-digit policy gives 9/4 shortcuts per odd inverse on the negative shadow

The [shortest negative preimage reduction](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md) asks about the minimum height at exact odd depth from −2. The [repeatable block bound](https://github.com/eliottcassidy2000/math/blob/7bb55ea9d58ef64f0fd213fac562e9ff812b62e9/research/collatz-negative-shadow-15-block-uniform-upper-bound.md) gives cost 7/3 per odd inversion. A one-step policy retaining nine ternary digits lowers it to 9/4. This is an upper bound, not proof of a positive height exponent at −2.

## Exact potential

In positive magnitudes the inverse packet is N→(2^a N+1)/3 and costs a shortcuts. Retain ternary units. At p=3^9 and q=p/3, n=N mod p determines the output modulo q for each legal a≤24. If that output is a unit y mod q, the next full state can be any of y,y+q,y+2q. All three are allowed in the policy check.

The replay constructs a nonnegative integer potential V on the 13122 unit states and verifies one legal action for each n with
```
4a−9 + max(V(y),V(y+q),V(y+2q)) ≤ V(n).
```
Start at zero and iterate the maximum of zero and the minimum left-hand side. The 153rd iterate is a fixed point, its maximum is 35, and V(2)=25. Thus summing the verified edge inequality along the actual negative preimage gives a unit-ending path of h odd inversions using ≤(9h+35)/4 shortcuts from every unit and ≤(9h+25)/4 from 2. It is not necessary to restart at another representative after a block, and the [one-slot terminal charge](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md), when needed, only adds a constant.

The odd magnitudes along a root-2 branch are distinct: a repetition would be a forward cycle reaching 2, which is not periodic for T_−. The earlier exact inverse-height product is bounded by the reciprocal of ∏_(i=1)^h(1−1/(6i+3))=Θ(h^(−1/6)), so N_min(h)=O(h^(1/6)(2^(9/4)/3)^h). In the existing first-spill construction, substituting L(2k−1)≤(9(2k−1)+25)/4 gives a smaller-source rival on an infinite progression with at most [2+(3/2)/log₂(3/2)]k+O(1) odd inputs. This improves the proven upper coefficient with numerator 5/3 without changing the lower coefficient.

## Why a generic root cannot answer the marked question

A fixed list of h positive delays and total ≤L has a numerator whose root coefficient is an invertible power of 2. Hence it names at most one root residue modulo 3^h. The lists number binom(L,h), so under Haar measure on ternary addresses the probability of any such path at L=floor(8h/5) is at most binom(L,h)/3^h. This is exponentially small: the entropy exponent is negative since 8^8<5^5·3^8. Summability shows a typical ternary root pays more than (8/5)h shortcuts eventually. This is not a pointwise lower bound for root 2, nor a claim about real magnitudes of arbitrary 3-adic roots. The outstanding question is still whether that marked root's rate strictly exceeds log₂ 3.

## Integer replay

```js
const p=3**9,q=p/3,S=Array.from({length:p},(_,i)=>i).filter(i=>i%3),power=[1];
for(let i=1;i<=24;i++)power.push(2*power.at(-1)%p);
const A=S.map(n=>Array.from({length:12},(_,j)=>(n%3===1?1:2)+2*j).flatMap(a=>{
 const y=((power[a]*n+1)%p)/3;
 if(y%1)throw Error("integrality");
 return y%3?[[4*a-9,y]]:[];
}));
function step(V){
 const W=new Int32Array(p);
 for(let j=0;j<S.length;j++){
   let u=1e9;
   for(const [w,y] of A[j])u=Math.min(u,w+Math.max(V[y],V[y+q],V[y+2*q]));
   W[S[j]]=Math.max(0,u);
 }
 return W;
}
let V=new Int32Array(p);
for(let j=0;j<153;j++)V=step(V);
const W=step(V);
if(!W.every((x,i)=>x===V[i])||Math.max(...V)!==35||V[2]!==25||
   V.filter(x=>x>0).length!==12780)throw Error("certificate");
for(let j=0;j<S.length;j++)if(!A[j].some(([w,y])=>w+Math.max(V[y],V[y+q],V[y+2*q])<=V[S[j]]))throw Error("legal action");
console.log({maximum:Math.max(...V),root2:V[2]});
```
