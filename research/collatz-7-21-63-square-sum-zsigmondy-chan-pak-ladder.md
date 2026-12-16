# The 7–21–63 ladder through square sums, primitive divisors, and Chan–Pak

Let a_k=(7·3^k−1)/2 and b_k=a_k+1. The old [Collatz address chart](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md) distinguishes the pair address from a legal shortcut. Here are exact readings of the same ladder using the [square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md), the primitive order clock, and Hamiltonian-path counts.

## Square sums: distance three, with a sharp confinement threshold

Join distinct positive integers when their sum is a perfect square. The endpoints have no edge (their sum has v₇=1) and no common neighbor (two positive squares cannot differ by one). Nevertheless they are at distance **exactly three** on every rung.

For even k≥2 put q=3^k. The path is

    (7q−1)/2 → (q+1)/2 → (q−1)/2 → (7q+1)/2.

Its three edge sums are 4q,q,4q. Thus 31→5→4→32 uses 36,9,36 and never exceeds 32. This achieves the least possible upper ceiling, since the larger endpoint is 32.

For an alternating path, lift the even positions by z↦9z+4, and the odd positions by z↦9z−4. Each edge sum is multiplied by 9 and each square root by 3. The opposite shifts keep opposite positions in different mod-9 classes and the same shift is injective within a class. A path of odd length lifts from (a_k,b_k) to (a_(k+2),b_(k+2)). If all labels lie below or at b_k and every even-position label lies strictly below b_k, then all lifted labels lie below or at b_(k+2). On odd rung 7 the path 7654→810→4666→7655 has roots 92,74,111. Its lifts cover every odd rung k≥7 inside the endpoint ceiling.

The remaining minimal ceilings for a three-edge path are:

| rung | path | minimum ceiling |
|---|---|---:|
|0|3→13→12→4|13|
|1|10→26→38→11|38|
|3|94→27→229→95|229|
|5|850→111→913→851|913|

For each row the replay enumerates the two endpoint neighbor lists at the proposed ceiling. There is exactly one cross edge between the lists, and it uses the ceiling. So there is an endpoint-confined shortest path for k=2,4 and all k≥6, and no such shortest path at 0,1,3,5.

There is an opposite exact statement about reflection. Write S=7·3^k. No edge inside [1,S−1] has an edge as its reflected image under x↦S−x. Otherwise a²+b²=2S; since −1 is nonsquare mod 7, both a,b are divisible by 7, contradicting v₇(2S)=1. Thus the endpoint-swapping reflection cannot carry a square-sum path to another square-sum path even where a short bridge exists.

## Zsigmondy: strip off the permanent factor to see the first collision

The raw pair sums have only prime support 3 and 7. But [a_i:b_i] and [a_(i+h):b_(i+h)] have cross determinant −(7·3^i/2)(3^h−1). Away from 2,3,7 their smallest nonzero collision gap mod p is exactly ord_p(3). By the [primitive-divisor theorem](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/0998-3.pdf#page=2), every h≥3 has a primitive prime for 3^h−1. The h=2 exception is 3²−1=8, and the first h=1 divisor 2 disappears in division by 2. At h=6 the only primitive prime is 7, already present from the shared factor. What is new is **one higher digit**: v₇(det)=1 if 6 does not divide h, and 2+v₇(h/6) otherwise, by lifting 3⁶−1=728. Thus mod 49 is the first nontrivial 7-adic collision read. Every other h≥3 has a genuinely fresh prime outside 2,3,7; h=3,4,5 give 13,5,11.

## Chan–Pak: an exact membership classification on this one ladder

The [audited Hamiltonian-path spectrum note](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) excludes 7 and 21 at every order. Starting from 63, every remaining 7·3^k is attained. For an explicit base, take vertices 0,…,7 in transitive order and reverse only 0→3, 0→4, 0→7. Vertex 0 can be first or last in one path each. For an internal position of 0, the two increasing arms have an end a∈{3,4,7} before 0 and a start b∈{1,2,5,6} after 0. For a>b the number of assignments is 2^(a−b−1); for a<b the only possible case is b=a+1, with one assignment. The counts for a=3,4,7 are 3,7,51: total 63. Appending a directed 3-cycle by ordinal sum multiplies the number of Hamiltonian paths by exactly 3, since no path can return to an earlier component. This checks the entire ladder, not the full [Chan–Pak conjecture](https://arxiv.org/abs/2308.10214).

The difference in updates matters. Chan–Pak counts advance one rung via multiplying by three. The square-sum lift advances two rungs, multiplying each root by three and each sum by nine. The signed Collatz branches a↦3a+1 and b↦3b−1 advance the algebraic pair by one rung, but fail to be the legal unhalved branches at some rungs. A common integer parameter does not identify the three path problems.

### Recheck the four exceptional ceilings

```js
for (const [a,M,U,V] of [[3,13,13,12],[10,38,26,38],[94,229,27,229],[850,913,111,913]]) {
  const nb=x=>Array.from({length:Math.floor(Math.sqrt(x+M))},(_,i)=>(i+1)**2-x)
    .filter(z=>z>=1 && z<=M && z!==a && z!==a+1);
  const p=nb(a).flatMap(u=>nb(a+1).filter(v=>u!==v && Number.isInteger(Math.sqrt(u+v))).map(v=>[u,v]));
  if(String(p)!==String([[U,V]]) || Math.max(U,V)!==M) throw Error("ceiling");
}
```
