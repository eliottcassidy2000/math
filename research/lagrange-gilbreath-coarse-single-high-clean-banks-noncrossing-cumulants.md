# Counting every clean optimal single-high interval bank by noncrossing cumulants

[Hardy's full fault frontier](https://github.com/eliottcassidy2000/math/blob/e7f3897a6eb13411376f17f2b467a2c0acf761d2/research/hardy-gilbreath-coarse-single-high-slot-exact-all-fault-budget.md) gives the optimal clean count ceil(K/2) on K ambiguous slots with one high value, trusted span, simple physical interval reads and uniform modular reports q≥2. The new result counts every optimum on the literal compressed physical menu (sites 0,...,K), not just one construction. Complementing the register handles one low value.

**Theorem.** Let M(x,u)=Σ m_n(u)x^n count set partitions on n ordered labels into pairs and at most one triple, with a triple weighted u and u²=0. Thus
`m_(2j)=(2j−1)!!`, `m_(2j+3)=u binom(2j+3,3)(2j−1)!!`, and m_0=1. Let C(x,u)=Σ c_n(u)x^n be determined uniquely by

    M(x,u)=1+C(x M(x,u),u).

Writing c_(2j)=a_(2j) and c_(2j+1)=u b_(2j+1), the clean optimal **quotient** counts are a_K for even K, 3b_K for odd K. The exact physical counts are 2a_K for even K and 6(1+1/K)b_K for odd K. The odd expression is integral by rotational symmetry. No claim about actual prime apex-only recovery or longer menus with additional physical replicas.

## Proof
An interval (i,j] separates high slots a and b iff exactly one of its two cut endpoints lies in the corresponding nonempty proper cyclic interval of boundary vertices. Thus every such cyclic interval must have a paid crossing edge. Adjacent-slot tests require every boundary vertex degree≥1. At exactly ceil(K/2) paid reads, even K forces degree one everywhere, hence a perfect matching. Odd K forces one vertex of degree two and all others degree one, hence a single path on three vertices and disjoint matching edges. Parallel edges cannot appear at these budgets: they'd force two vertices of degree≥2. Each graph induces a partition into connected components of sizes 2 and, for odd K, one size 3.

Say two component blocks cross when four cyclically ordered distinct labels alternate between them. Merge crossing blocks until no crossings remain. This gives the least noncrossing coarsening (any noncrossing coarsening must merge each crossing, so the operation is canonical). A proper nonempty cyclic interval with no crossing paid edge is precisely a union of entire graph components; if so it and its complement are a noncrossing coarsening with two blocks. Conversely, a noncrossing partition with more than one block has a proper interval block: take an innermost block between two consecutive vertices of another block, or take the block itself if already an interval. Thus the desired condition holds iff the least noncrossing coarsening is one block.

Let c_n count precisely those original pair/triple partitions whose noncrossing closure is one block. Every partition decomposes uniquely into its noncrossing closure blocks with an irreducible partition on each block. The block containing the first vertex, of size j, leaves j independent ordered gaps containing arbitrary pair/triple partitions. This proves M=1+Σ c_j x^j M^j, also with the triple variable truncated at u². The path on a triple has exactly three choices of its degree-two center; pair components have no choices. This proves the quotient counts.

In the literal interval menu, a selected edge meeting fused vertex 0 can be realized by either physical endpoint 0 or K, independently. All other edges have a unique realization. For even K, ground has degree one, so every quotient bank has exactly two physical lifts. For odd K, ground has degree two in 1/K of the labeled configurations (rotate the unique center around all K vertices) and degree one otherwise. Hence average physical multiplicity 4/K+2(K−1)/K=2+2/K. This yields the formula and handles K=2,3 directly.

## Counts

K | quotient | physical
--|--:|--:
2 | 1 | 2
3 | 3 | 8
4 | 1 | 2
5 | 15 | 36
6 | 4 | 8
7 | 126 | 288
8 | 27 | 54
9 | 1395 | 3100
10 | 248 | 496
11 | 18678 | 40752
12 | 2830 | 5660
13 | 289926 | 624456
14 | 38232 | 76464
15 | 5090220 | 10859136
16 | 593859 | 1187718
17 | 99466371 | 210634668
18 | 10401712 | 20803424
19 | 2138575590 | 4502264400
20 | 202601898 | 405203796

Independent brute force through K=11 generated all matching or single-path-with-matching graphs and checked every proper cyclic interval for an actual crossing. It agrees with the cumulant recurrence. Replay:
```js
let expected=[{"K":2,"q":1,"p":2,"test":1},{"K":3,"q":3,"p":8,"test":3},{"K":4,"q":1,"p":2,"test":3},{"K":5,"q":15,"p":36,"test":30},{"K":6,"q":4,"p":8,"test":15},{"K":7,"q":126,"p":288,"test":315},{"K":8,"q":27,"p":54,"test":105},{"K":9,"q":1395,"p":3100,"test":3780},{"K":10,"q":248,"p":496,"test":945},{"K":11,"q":18678,"p":40752,"test":51975}];
for(let {K,q,p,test} of expected){
 let Q=0,P=0,T=0;
 function check(E){
  T++;for(let a=0;a<K;a++)for(let l=1;l<K;l++){
   let inside=x=>(x-a+K)%K<l;
   if(!E.some(([u,v])=>inside(u)!==inside(v)))return;
  }
  Q++;P+=2**E.filter(e=>e.includes(0)).length;
 }
 function pairs(V,E){if(!V.length){check(E);return;}let a=V[0];for(let j=1;j<V.length;j++)pairs(V.filter((_,i)=>i!==0&&i!==j),E.concat([[a,V[j]]]));}
 let V=Array.from({length:K},(_,i)=>i);
 if(K%2===0)pairs(V,[]);else for(let c of V)for(let i=0;i<K;i++)if(i!==c)for(let j=i+1;j<K;j++)if(j!==c)pairs(V.filter(v=>v!==c&&v!==i&&v!==j),[[c,i],[c,j]]);
 if(Q!==q||P!==p||T!==test)throw Error(K);
}
```

## Three archive directions
- [S665 address-coordinate derivative repair](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/07-reflections/address-coordinate-derivative-repair-s665.md) retains deleted boundary labels rather than just their scalar deck. The two possible physical ground contacts are the actual addresses behind a projected edge.
- [Order-five fixed projection and 72-code support gate](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/07-reflections/order5-fixed-projection-and-the-72-code-support-gate.md) distinguishes aggregate weight from which marked support coordinates occupy the same block. Here degree-one tests pass for all matchings, but a closed interval of blocks is a global support obstruction.
- [Sun 2-4-6-8 exact hole](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/07-reflections/sun-2468-counterexample-local-global-carry-frontiers-20260824.md) distinguishes local modular admissibility from actual bounded lifts. Analogously, every single-site cut can pass while a longer cyclic interval fails; the noncrossing closure is the missing global gate, not an arithmetic proof of Sun or Gilbreath.

Littlewood's restricted-cut framework and Heraclitus's physical endpoint multiplicity motivate this count. The untouched question is enumeration and structure at d≥2, especially two-high words, not merely the single-high clean case.
