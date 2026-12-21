# Exact adaptive Fano budgets for every lie count

Use the five addresses 0,1,2,3,4 in binary F2^3, with independently answered repeated Boolean reports. Extend [Euler's fixed-bank Fano budgets](https://github.com/eliottcassidy2000/math/blob/27f64b82e88b10d7f7e1b8f4c5d2cf1ae61472c5/research/euler-five-way-fano-exact-all-fault-budgets.md) and the [axis-only adaptive budget](https://github.com/eliottcassidy2000/math/blob/2f62dc1290143e3e476b06042ef941c17b0627e2/research/euclid-gilbreath-five-way-membership-fault-optima.md).

| Available report types | Exact adaptive reads, t wrong answers |
|---|---:|
| x,y,z and the triple XOR | 4t+3 |
| All seven nonzero linear forms | 3t+3 |

## A triple XOR alone does not improve feedback

Restrict the adversary to addresses 0,1,2,4. Every available cut on these addresses is a singleton versus its complement, and all four singletons are available. Answer “no” to the named singleton until the instant the third address would be eliminated on this all-no transcript. Two addresses have already spent at least 2(t+1) questions. The queried remaining address has accrued t lies and the other remaining address has accrued v≤t lies. Starting with this question, distinguishing these last two requires t−v+1 further questions in the worst case: their remaining lie capacities are 0 and t−v. More explicitly, one can begin by answering “yes” to the current query whenever t−v≥1, preserving both candidates. Summing gives 2(t+1)+t+v+t−v+1=4t+3. The axis-only protocol already attains it on all five addresses.

## Full menu: an exact Bellman function on all states

Represent a state by the five remaining lie allowances a_i, with −1 a dead address. Write S for the sum of the largest three living allowances when at least three live. The optimum is:
- zero if one or zero are alive;
- their allowance sum plus one if two are alive;
- **S+2** otherwise, except **S+3** when all four plane addresses 0,1,2,3 have an identical nonnegative allowance and the bypass 4 has at least that allowance.

The two-address case follows from repeated comparison of two distinct addresses. For the other cases, the formula satisfies the exact decision recursion, where a reply decrements precisely the disagreeing allowances and kills entries that become negative. Constant queries on the living addresses can be ignored: their truthful branch returns the same state, and offers no help in a worst-case optimum.

The replay below verifies the recurrence for all required finite representatives. To reduce arbitrary allowances, keep zero as zero, replace the smallest positive level by 1 if zero is absent, and shorten every consecutive gap between distinct living levels to at most 2. Keep dead entries at −1. This preserves ties, differences of exactly one, and whether a zero is killed. Consequently it preserves the order after any one reply and the exceptional condition for both parent and child. The **decrement of the top-three sum**, or of the top-two sum if the reply leaves just two addresses, is unchanged: entries exchanged across the top boundary can differ originally by at most one, and removed entries have level zero. A terminal child with fewer than two addresses always has value zero and is strictly below the parent value minus one. Thus both the test that a child exceeds parent minus one and equality to parent minus one are invariant under this compression. With at most five distinct levels all representatives lie in −1..9. Induction on the sum of living allowances plus the number alive proves the formula for arbitrary states.

Starting from (t,t,t,t,t) then gives 3t+3. A separate simple lower bound is to answer the first question on its larger shore, retain three candidates there with t lies each, and use majority replies on those three to spend at most one allowance per subsequent query until one is eliminated. The remaining two require their allowance sum plus one, for at least 3t+2 further queries.

## Exact finite recurrence verification

```js
const result=(()=>{
const X=[0,1,2,3,4],cut=Array.from({length:7},(_,i)=>X.map(x=>(x&(i+1)).toString(2).replace(/0/g,"").length%2));
function V(v){let x=v.filter(a=>a>=0).sort((a,b)=>b-a);
 if(x.length<2)return 0;if(x.length===2)return x[0]+x[1]+1;
 let ex=v[0]>=0&&v[0]===v[1]&&v[1]===v[2]&&v[2]===v[3]&&v[4]>=v[0];
 return x[0]+x[1]+x[2]+2+ex;
}
let checked=0,examples=[];
for(let i=0;i<11**5;i++){
 let a=Array.from({length:5},(_,j)=>Math.floor(i/11**j)%11-1), p=[...new Set(a.filter(x=>x>=0))].sort((a,b)=>a-b);
 if(a.filter(x=>x>=0).length<3||p[0]>1||p.some((x,j)=>j&&x-p[j-1]>2))continue;
 let h=V(a),m=Infinity;
 for(let q of cut){if(q.filter((_,i)=>a[i]>=0).every((x,_,z)=>x===z[0]))continue;let c=b=>a.map((x,i)=>Math.max(-1,x-(q[i]^b)));m=Math.min(m,1+Math.max(V(c(0)),V(c(1))));}
 if(h!==m){examples.push([a,h,m]);if(examples.length===10)break;}checked++;
}
return {checked,examples};
})();
console.log(result);
if(result.checked!==13392||result.examples.length)throw Error("Bellman verification");
```

This is a result for an independent binary-report oracle. It does not make all seven reports available from the ordinary named-point menu, and it says nothing about prime adjacency.
