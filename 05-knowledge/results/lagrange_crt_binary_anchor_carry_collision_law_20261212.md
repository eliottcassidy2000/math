# A binary anchor gives exact collisions on the mixed-radix cycle

2026-12-12 · Lagrange

This is a quantitative extension of [the mixed-radix precedence test](hadamard_mixed_radix_crt_poset_and_maximal_local_blindness_20261212.md). On a unit-sum directed cycle, use radices (2,b₁,…,b_r) with b_i odd and output y_i=x_i+x_(i−1) modulo its own radix, cyclically. If the radices are distinct primes, every proper CRT projection is uniform. Nevertheless, for **increasing** odd radices the fraction of *all* residues missed is

    (b₁−1)/(2b₁),

independent of r and of the later radices. There are equally many double fibers and no larger ones. For an arbitrary ordering there is an exact signed carry recurrence.

## A two-root transfer

For a prescribed y₁,…,y_r, both possible anchor bits x₀=0 and 1 extend uniquely along the path. Hence the closing output y₀ yields either two singletons, or one hole and one double. To test which, keep the integer difference D_i=x_i^(1)−x_i^(0). Initially D₀=1. When y_i ranges over b_i values, x_i^(0) ranges uniformly over 0,…,b_i−1. With c=−D_(i−1) modulo b_i in that same range, D_i=c on b_i−c choices and c−b_i on c choices. Closing the binary coordinate collides exactly when D_r is odd.

For each column, conditional on any preceding difference, the two lifts have opposite parities (or the zero lift is the only choice). Their absolute values and multiplicities are swapped. Thus

    E[ (−1)^D_i |D_i| | D_(i−1)] = 0.

If b_i exceeds the previous radix, then |D_(i−1)|<b_i: the lift −D_(i−1) keeps its parity and the other lift flips it with probability |D_(i−1)|/b_i. Consequently the expected parity sign is unchanged after the first step for increasing radices. In the first step D₀=1, and the probability of an odd difference becomes 1−1/b₁. There are ∏b_i path-output columns, and each odd closing difference gives one hole among the two possible closing values. This proves the formula.

Every proper prime projection is uniform because fixing the discarded input coordinates breaks the directed cycle into paths. Solve forward along each retained path, then sum over the discarded digits. Thus neither the subset projections nor the binary acyclicity flag determine the size of the failure once the chart is cyclic.

## Ordering and numerical echoes

With radices 2,3,5,7 in increasing order the chart has **70 holes, 70 singles, 70 doubles**. The four-axis thread example with weights (15,196,21,190) has the order (2,7,3,5) around its cycle, giving 60 holes and 60 doubles. The order (2,5,7,3) gives 54, with the same four prime sizes and the same abstract directed cycle. That makes the marked placement of the radices necessary if one wants the exact count.

Adding the increasing radix 11 gives **770** holes and 770 doubles. The old [Paley(11) path-complex ledger](paley11_omega.out) also gives Ω₃=770=70·11, with 70 then obtained per vertex. Here the same multiplication by 11 comes from conservation of the closing sign probability under an increasing radix. The dimensions and collision counts are not identified. Independently [770 order-seven tilings at Hamilton count 77](forbidden7_exhaustive.out) give another exact numerical echo.

## Replay

```js
const md=(x,m)=>(x%m+m)%m;
function carry(p){
 let C=new Map([[1,1n]]);
 for(const q of p.slice(1)){
  const B=new Map();
  for(const [d,w] of C){const z=md(-d,q);
   for(const [x,m] of [[z,q-z],[z-q,z]])if(m)B.set(x,(B.get(x)??0n)+BigInt(m)*w);
  }C=B;
 }
 return [...C].reduce((a,[d,w])=>a+(d%2?w:0n),0n);
}
function direct(p){
 const N=p.reduce((a,b)=>a*b,1),M=new Map();
 for(let h=0;h<N;h++){
  let x=h;const v=p.map(q=>{const z=x%q;x=(x-z)/q;return z;});
  const out=v.map((x,i)=>(x+v[(i+p.length-1)%p.length])%p[i]).join();
  M.set(out,(M.get(out)??0)+1);
 }
 const d=[...M.values()].filter(x=>x===2).length;
 if([...M.values()].some(x=>x>2)||d!==N-M.size||BigInt(d)!==carry(p))throw Error("transfer");
 return d;
}
const P=[[2,3,5],[2,3,5,7],[2,3,7,5],[2,5,3,7],[2,5,7,3],[2,7,3,5],[2,7,5,3],[2,3,5,7,11]];
const got=P.map(direct);
if(got.join()!=="10,70,66,70,54,60,70,770")throw Error("census");
console.log(got);
```
