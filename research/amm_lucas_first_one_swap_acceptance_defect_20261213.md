# First sharp obstruction to optimal fair acceptance by one swap

Extend the [length-one optimality theorem](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da) and the [disjoint-block rejection construction](https://github.com/eliottcassidy2000/abstract-structures/commit/db37aab2c0fbbe9c150c9459822495b9d5886664). Length two differs already for the Lucas band of width n=10 and interval length a=2. The interval starts are the submasks of 8: 0 and 8. Thus H is XOR of two two-input ANDs, with six inert marks in between.

At Hamming weight six, there are 110 words of output 1 and 100 of output 0. The unique word containing just the six inert marks is an **isolated zero** in the opposite-output one-swap graph: one swap cannot fill either block. Therefore an involution limited to one swap can pair at most 99 words from each output, while the unrestricted Hamming bound is 100 pairs. This is the smallest width with any shortfall, by the finite replay of all Lucas bands and all weights through width ten.

**The deficit is exactly one pair, and two swaps repair it.** Let (x,y) be the counts in the two active blocks; the inert count is 6−x−y. The output-zero types (0,0),(0,1),(1,0),(1,1),(2,2) have sizes 1,12,12,60,15; the output-one types (0,2),(2,0),(1,2),(2,1) have sizes 15,15,40,40. Send 12 from (0,1) to (0,2), 12 from (1,0) to (2,0), 15 from (2,2) to (1,2), and split the 60 from (1,1) as 20 to (1,2) and 40 to (2,1). These are legal one-swap transitions. For each transition the bipartite graph between concrete words is biregular, by permuting the two blocks internally and the inert pool. Distribute the specified flow uniformly over that transition's edges; the bank capacities imply each concrete word receives fractional weight at most one. Bipartite matching integrality now gives 99 disjoint pairs. Adding a unit of flow from (0,0) to (0,2) uses two swaps, and makes 100 pairs possible. The observed apex and common unknown bias are preserved exactly as in the length-one theorem. Neither matching is an AMM deadline algorithm.

```js

const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
function test(n,a,w){
 const m=n-a, I=[];for(let s=m;;s=(s-1)&m){I.push(((1<<a)-1)<<s);if(!s)break}
 const H=x=>I.reduce((p,i)=>p^+((x&i)===i),0),A=Array.from({length:1<<n},(_,x)=>x).filter(x=>pop(x)===w);
 const O=A.filter(x=>H(x)),E=A.length-O.length,T=new Map();
 function augment(x,seen){for(let i=0;i<n;i++)if(x>>i&1)for(let j=0;j<n;j++)if(!(x>>j&1)){
   const y=x^(1<<i)^(1<<j);if(H(y)||seen.has(y))continue;
   seen.add(y);if(!T.has(y)||augment(T.get(y),seen)){T.set(y,x);return true}
 }return false}
 for(const x of O)augment(x,new Set());
 return [O.length,E,T.size,I]
}
let cases=0;for(let n=2;n<=10;n++)for(let a=1;a<=n;a++)for(let w=0;w<=n;w++){
 const Q=test(n,a,w);if(Q[2]<Math.min(Q[0],Q[1])){console.log({n,a,w,Q});cases++}
 if(cases>=20)break
}

if(cases!==1)throw Error('unexpected census');
```
