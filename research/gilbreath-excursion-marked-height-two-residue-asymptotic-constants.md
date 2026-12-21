# The marked excursion height has two residue-class asymptotic constants

Extends [Euler's exact divisor test and improved bound](https://github.com/eliottcassidy2000/math/blob/89d707d6cb6092bd3f1910bee9f08f95313d9359/research/euler-gilbreath-excursion-height-exact-divisor-test.md) for the [unique paired-checkpoint wheel optimum](https://github.com/eliottcassidy2000/math/blob/e06c80534211e47e102b428a4942b0926331fed8/research/gilbreath-zero-excursion-paired-checkpoint-unique-crt-height.md). The mod-four seam does not merely cost bounded overhead. It determines two distinct sharp leading constants, and for the actual growing prime bank the sharp lower product is eventually attained.

Write M=Pm,c=PC, A=2m−C and B=2m+C. Then
```
0<A<B<5A/3, A+B≡0 mod 4, AB=KQ, gcd(m,Q)=1.
```
Here Q is the squarefree product of the unforced odd primes and is coprime to 6. The condition gcd(m,Q)=1 is equivalent to each prime of Q dividing exactly one factor A,B.

## 1. Mod-four product obstruction

If A,B are odd, A+B≡0 mod4 forces AB≡3 mod4. If they are even, AB≡0 mod4 (and when both twice odd, the sum condition is automatic). Thus the positive integer multiplier K satisfies
```
Q≡3 mod4: K≡1 or0 mod4, first possible K=1;
Q≡1 mod4: K≡3 or0 mod4, first possible K=3.
```
Define K0=1 or3 respectively. Since A<B, the exact lower bound becomes
```
M > (P/2) sqrt(K0 Q).
```
This hidden mod-four seam is a genuine sqrt(3) cost difference. It cannot be removed by a better choice of local signs.

For any fixed positive product T=KQ, the ratio constraint says sqrt(3T/5)<A<sqrt(T). The height m=(A+T/A)/4 strictly decreases as A grows in this interval. Moreover any admissible factor pair at K=1 or3 has
```
sqrt(KQ)/2 < m < (2/sqrt(15)) sqrt(KQ),
```
since the largest permitted ratio is 5/3. The upper ends for K=1 and K=3 are below the lower ends for all larger admissible multipliers, respectively. Thus if the closest divisor below sqrt(K0Q) is reasonably balanced (ratio <5/3), that *alone* gives the global optimum. There is no need to search any further multiplier or sign profile. For K0=3, the additional factor3 is coprime to Q and the product remains squarefree.

## 2. For the growing checkpoint bank the first product eventually always wins

Let Q_r be the product of all unforced primes up through 6r+2, i.e. the least universal cardinality cutoff for the union of all excursion words. By the paired checkpoint theorem, its factors comprise the primes between ~4r/3 and 6r, up to bounded endpoint shifts. Then
```
M_min(r) = (1+o(1)) (P_r/2) sqrt(K0(r) Q_r).
```
Proof of a balanced factor split, including odd number of prime factors and the mod-four extra factor3:

Fix ε>0 small. By the prime number theorem, the two disjoint intervals
[2r,(2+ε/8)r] and [(2+3ε/8)r,(2+ε/2)r]
both contain Θ_ε(r/log r) factors of Q_r. Pick equally many from each and pair low to high. Each pair ratio lies between 1+δ_ε and 1+ε, with δ_ε>0, so the sum of these log ratios is ≫_ε r/log r. Pair the remaining primes in their sorted order after removing one singleton if their number is odd. Every remaining pair ratio is ≤1+O(ε) for sufficiently large r; this is because all original consecutive prime ratios are 1+o(1) from the prime number theorem, and a removed cluster lies within one narrow multiplicative interval. We may take the initial ε smaller by a fixed factor to obtain any desired final error.

Put the possible singleton and the possible K0=3 factor into an initial shore, producing log imbalance O(log r). Then orient each selected low-high pair to oppose the current log imbalance. The total selected log weight exceeds the initial imbalance, so after the special pairs the absolute imbalance is ≤log(1+ε). Every subsequent pair oriented greedily has log ratio O(ε), preserving that bound up to the fixed factor. Each prime factor was assigned intact to one shore. Therefore there is a split of K0Q_r with factor ratio 1+o(1). The product is squarefree and odd, its factors are distinct, and their sum is automatically 0 mod4 since K0Q_r≡3 mod4. For all sufficiently large r it lies strictly within 5/3 and attains the first admissible product. Exact optimization within that product can only improve the bound. Together with the strict lower bound this proves the two asymptotic constants.

Neither the prime number theorem nor the balancing step guarantees a prime occurrence at the resulting offsets: this is an optimization theorem about the common marked local comparison and its height.

## 3. Exact small-r census

For the full bank B=6r+2, exhaustive closest-divisor search gives:
```
r   #Q factors  K0  ratio(B/A)    min m (when first product viable)
1   2           1   1.40000000     3
2   4           3   1.36190476     62
3   5           1   3.09907121     first product fails
4   5           1   5.56292906     first product fails
5   7           3   1.09113440     26789
6   8           3   1.02992890     162814
7   9           3   1.01502243     2061040
8   10          1   1.00319438     8157615
9   10          1   1.00167722     16471345
10  12          3   1.00230513     1711515158
11  13          1   1.00258829     8088306474
12  14          3   1.00011408     244615519865
13  14          3   1.00013279     498793463090
14  15          1   1.00465062     2623616416960
15  16          1   1.00027562     24751081404834
16  16          3   1.00010526     88039334599661
17  18          1   1.00012860     5184363253269729
18  20          3   1.00000098     969753125404370128
19  21          3   1.00000268     10308617125411645960
20  21          3   1.00000268     10308617125411645960
21  21          1   1.00005479     12454968802118872970
22  21          1   1.00007110     25603388435226094725
23  23          3   1.00000958     6119638325813315991695
24  23          3   1.00000958     6119638325813315991695
```
Only r=3 and4 fail at the first product in this range. Both have Q≡3 mod4; K=4 fails too because it reduces to the same divisor ratio after dividing both factors by2. Their exact minima occur at K=5:
```
r=3: Q=323323, A=1235, B=1309, m=636, C=37.
r=4: Q=1062347, A=2185, B=2431, m=1154, C=123.
```
The next admissible multiplier is8, whose lower height already exceeds these witnesses. Thus every displayed m is the exact marked minimum, not a greedy bound.

Replay (closest divisor and parity theorem; small exceptions independently checked by direct division):
```js
for(let r=1;r<=24;r++){
 let U=[];for(let p=3;p<=6*r+2;p+=2){let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break}if(prime&&(p%4===1?r<3*((p-1)/4):r<3*((p-3)/4)+1))U.push(BigInt(p))}
 let Q=U.reduce((a,b)=>a*b,1n),K=Q%4n===3n?1n:3n,T=K*Q,F=K===3n?[3n,...U]:U;
 let a=0n;function walk(i,d){if(d*d>=T)return;if(i===F.length){if(d>a)a=d;return}walk(i+1,d);walk(i+1,d*F[i])}walk(0,1n);
 let b=T/a;console.log(r,String(K),String(a),String(b),3n*b<5n*a?String((a+b)/4n):"fails")
}
```

Historical connections: this is the exact analogue of the even/odd tournament metagraph seam, the old {3,5,15} transition now selects the product multiplier (3 generically on one parity class, 5 for two early exceptional levels), and the Ferrers two-leg splitting becomes a multiplicative balancing of prime atoms. The arithmetic comparison object preserves local signs and exact height, bringing the absolute-shtuka candidate question into an explicit finite model. It still does not provide unbounded integral multiplicity at bounded height or prove Gilbreath.
