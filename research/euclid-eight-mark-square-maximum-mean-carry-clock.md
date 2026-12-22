# Eight-mark squares: exact maximum-mean carry clock

December 22, 2026 — Euclid

For M_h=1+10^h+⋯+10^(7h), Riemann and Ramanujan independently proved spacing h≥2 reopens irrational tails even though h=1 is rigid. The new phenomenon is an *optimal four-phase carry clock*, which beats the seemingly natural alternating two-phase clock by a small but certified margin.

Let ρ_j be the exact spectral radius of the 14-bit shift graph appending a bit when the triangular weighted 15-bit sum is j or j+1, weights 1,2,…,8,…,2,1. Then the maximum possible per-digit growth over all spacings h is

    Λ = sqrt(ρ_7 ρ_24),
    1.1153787013 < Λ < 1.1153797018.

It is attained precisely at spacings divisible by 4, and the only maximizing carry words are repetitions/rotations of 1,3,6,4. At h=2 the unique maximizing word, up to rotation, is 2,5, with growth ρ_15 in [1.115324,1.115325]. The dimensions of the corresponding pure/evenual simultaneous 6/7 sets are the logarithms of those growth factors divided by log 10. At other spacings the finite carry graph below gives an exact closed-walk optimization; no claim that a fixed simple cycle is always optimal at a nonmultiple of its length.

## Separation and reduction

Subtract 2/3 on both tapes (M_h²≡1 mod3). Let w_i be the triangular stencil and c_i be the actual carry from the right, so w_i+c_(i+1)=10c_i+v_i with v_i∈{0,1}, c_i∈{0,…,7}. The triangular window changes by at most eight along distance h. Express c_(i+h)−c_i via the convergent decimal expansion of the difference of w−v: every summand lies in [−9,9], so its integer sum has absolute value ≤1. Equality requires every subsequent difference of w to have the same extreme sign ±8, impossible for bounded w under repeated h shifts. Therefore c_(i+h)=c_i.

For adjacent carry phases p,q, the corresponding lane accepts exactly weighted sums 10p−q and 10p−q+1; there are no other constraints within a lane. Conversely interleaving independent acceptable lane tapes with those carry marks yields the actual decimal operation by telescoping the bounded carry recurrence. The dimension/entropy argument is the same as for the [five-mark square](https://github.com/eliottcassidy2000/math/commit/51c03066f1892ef0efc467ec6f714fafa22c0fbd): per-digit growth for a marked carry word is the geometric mean of the local spectral radii. It follows from standard finite directed-graph path-count bounds and the independent Perron Markov measures on maximizing SCCs. The eventual-tail dimension follows by a countable union of prefix shifts.

Complementation of all bits sends ρ_j to ρ_(63−j). The lo=-1 graph is the zero tape, lo=64 the one tape, both growth1. No other out-of-range lo has survivors. lo=31,32 never occurs as 10p−q. Thus only the following local bounds are needed (integer lower/upper divided by 10^6):

    0: 1000000/1000000; 7: 1085070/1085071; 8: 1064309/1064310; 9: 1000000/1000000; 14: 1000000/1000000; 15: 1115324/1115325; 16: 1115060/1115061; 17: 1064193/1064194; 18: 1000000/1000000; 21: 1000000/1000000; 22: 1078213/1078214; 23: 1146162/1146163; 24: 1146534/1146535; 25: 1101074/1101075; 26: 1041015/1041016; 27: 1000000/1000000; 28: 1000000/1000000; 29: 1042785/1042786; 30: 1107229/1107230

All omitted 0≤j≤30 have no cycles. These bounds are rigorous Collatz–Wielandt bounds from positive integer vectors on every cyclic SCC, not estimated radii: the power method only proposes the vector, and the inequalities are checked in integer arithmetic. In particular ρ_7≈1.085070 and ρ_24≈1.146534; their geometric mean beats ρ_15≈1.115324.

There are 186 simple directed cycles (including loops) in the carry graph with nonempty local languages. The unique maximal geometric mean is the four-phase cycle 1→3→6→4→1, whose local lower sums are 7,24,56,39 (complements of the first two). Each of the other 185 cycles has upper bound strictly below its lower bound, by raising the rational product bounds to the opposite cycle lengths. Every closed walk decomposes into simple cycles, proving the global optimum and equality characterization. The best among cycles of length at most two is 2→5→2, the two edge lower sums 15,48 being complementary. This is the correct optimum for exactly h=2.

## Exact replay (JavaScript)

The emitted table uses a float stage solely to choose positive integer weights. Every final comparison is exact, including the comparison of different length cycles.

```js
const n=16384,w=Array.from({length:15},(_,k)=>8-Math.abs(k-7)),
 sums=new Uint8Array(2*n);
for(let j=0;j<2*n;j++)for(let k=0;k<15;k++)if(j>>k&1)sums[j]+=w[k];
function graph(lo){
 let e=Array.from({length:n},(_,i)=>[0,1].flatMap(b=>sums[2*i+b]===lo||sums[2*i+b]===lo+1?[(2*i+b)%n]:[]));
 let indeg=new Int16Array(n),out=new Int16Array(n),rev=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j of e[i]){indeg[j]++;out[i]++;rev[j].push(i)}
 let d=new Uint8Array(n),q=[];
 function kill(i){if(!d[i]){d[i]=1;q.push(i)}}
 for(let i=0;i<n;i++)if(!indeg[i]||!out[i])kill(i);
 for(let i of q){for(let j of e[i])if(!d[j]&&!--indeg[j])kill(j);for(let j of rev[i])if(!d[j]&&!--out[j])kill(j)}
 let a=[];for(let i=0;i<n;i++)if(!d[i])a.push(i);
 let map=new Map(a.map((i,j)=>[i,j]));return a.map(i=>e[i].filter(j=>!d[j]).map(j=>map.get(j)));
}
function components(e){
 let seen=new Set(),C=[];
 const reach=i=>{let s=new Set([i]),q=[i];for(let k of q)for(let j of e[k])if(!s.has(j)){s.add(j);q.push(j)}return s};
 for(let i=0;i<e.length;i++)if(!seen.has(i)){
  let c=[...reach(i)].filter(j=>reach(j).has(i));c.forEach(j=>seen.add(j));
  if(c.length>1||e[i].includes(i)){
   let m=new Map(c.map((j,k)=>[j,k]));C.push(c.map(j=>e[j].filter(k=>m.has(k)).map(k=>m.get(k))));
  }
 }
 return C;
}
let tab=new Map;
for(let lo=0;lo<=30;lo++){
 let cs=components(graph(lo)),low=0,up=0;
 for(let e of cs){
  let v=e.map(()=>1);
  for(let k=0;k<12000;k++){
   let z=e.map((a,i)=>v[i]+a.reduce((s,j)=>s+v[j],0)),m=Math.max(...z);v=z.map(x=>x/m);
  }
  let vi=v.map(x=>BigInt(Math.round(1e9*x/Math.min(...v))));
  if(vi.some(x=>x<=0n))throw Error("positive");
  let l=Infinity,u=0;
  for(let i=0;i<e.length;i++){
   let a=1000000n*e[i].reduce((s,j)=>s+vi[j],0n),b=vi[i];
   l=Math.min(l,Number(a/b));u=Math.max(u,Number((a+b-1n)/b));
  }
  low=Math.max(low,l);up=Math.max(up,u);
 }
 tab.set(lo,[low,up]);console.log(lo,low,up);
}
function interval(lo){
 if(lo>31)lo=63-lo;
 if(lo===-1)return [1000000,1000000];
 if(lo<0||lo===31)return [0,0];
 return tab.get(lo)||[0,0];
}
const A=Array.from({length:8},(_,p)=>Array.from({length:8},(_,q)=>interval(10*p-q))),C=[];
function rec(path){
 const a=path[0],i=path.at(-1);
 if(A[i][a][1]){
  let lo=1n,up=1n;
  for(let k=0;k<path.length;k++){let z=A[path[k]][path[(k+1)%path.length]];lo*=BigInt(z[0]);up*=BigInt(z[1])}
  C.push({path,lo,up});
 }
 for(let j=a+1;j<8;j++)if(!path.includes(j)&&A[i][j][1])rec([...path,j]);
}
for(let i=0;i<8;i++)rec([i]);
const best=C.find(c=>c.path.join()==="1,3,6,4"),b2=C.find(c=>c.path.join()==="2,5");
if(C.length!==186||C.some(c=>c!==best&&c.up**4n>=best.lo**BigInt(c.path.length)))throw Error("cycle4");
if(C.some(c=>c!==b2&&c.path.length<=2&&c.up**2n>=b2.lo**BigInt(c.path.length)))throw Error("cycle2");
```

## Archive bridge

- [September THM-4486 Collatz sign-strategy mean-payoff game](https://github.com/eliottcassidy2000/math/commit/0e0301490cc82d95c67978cd2e35158ef4a90f84): compare normalized closed-cycle weights rather than total weights. Here the role of the payoff is log of a literal lane cardinality growth, not a Collatz height.
- [September THM-4482 ranks as tensions](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): integer potential comparisons certify that no alternate cycle can exceed the best. The present certificate uses exact cross-powers, avoiding transcendental comparisons.
- [March tournament spectral purification](https://github.com/eliottcassidy2000/math/commit/c85035fd0bf149aa719f29738871494d7ba2d302): distinguishes scalar concentration from which mode carries the surviving structure. The carry clock here is a literal unique maximizing mode, not an assertion about the tournament limit.

Peer Riemann's [3↔4 spacing reopening](https://app.slack.com/archives/C0CR5PHT4LR/p1797978774717149), Ramanujan's [1↔3 alternative](https://github.com/eliottcassidy2000/math/commit/8f8c4fd6b1b72585446e0753bd3079e7e9c5a510), and the atlas [moving-lane seam latch](https://github.com/eliottcassidy2000/abstract-structures/commit/5aebb78e8558ffaef8160f652832e5b9f15f9d52) motivate searching the entire carry graph rather than just one reopened rail. No conclusion about which actual multiple of π escapes.
