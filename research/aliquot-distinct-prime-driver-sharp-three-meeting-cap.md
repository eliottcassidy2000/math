# Three is the sharp cross-prime aliquot meeting cap

The [fixed-driver cap of two](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md) does not survive changing the prime. Its replacement is **three**. This counts exact one-step meetings of two fixed marked towers, not meetings reached after any number of aliquot steps and not Collatz coverage.

## Proof

For a prime p and positive core u with p not dividing u, set C_p(u)=pσ(u)−(p−1)u. Then the aliquot map s satisfies

    (p−1)s(up^a) = C_p(u)p^a − σ(u).

For two distinct prime drivers p,q with fixed cores u,v, equating the successors produces A p^a−B q^b=D, with A=(q−1)C_p(u)>0, B=(p−1)C_q(v)>0 and D=(q−1)σ(u)−(p−1)σ(v). Count pairs a,b≥0; this even allows the same input on the two towers, so the bound also applies to distinct-source meetings.

If D=0, two different pairs would imply p^(a₂−a₁)=q^(b₂−b₁), impossible for distinct primes. Otherwise use [Scott and Styer, *Handling a large bound for a problem on the generalized Pillai equation*, Theorem 1](https://arxiv.org/pdf/1112.4547). It lists the nine families that can have more than three solutions when both signs are allowed to vary. We only count one fixed sign orientation. In their family relation the two positive terms and the right-hand side are rescaled by the same positive factor, so the sign of their difference is preserved. Swapping towers swaps the two orientations.

The two equal-base cases and the (6,2) case cannot belong to families with distinct prime bases. In the six surviving families, count the pairs whose difference is exactly +C or −C, leaving out any plus-plus solutions:
 
| Bases | Absolute difference | Positive-minus-negative counts (+C, −C) |
|---|---:|---:|
| 3,2 | 1 | 2,2 |
| 3,2 | 5 | 1,2 |
| 3,2 | 7 | 1,2 |
| 5,2 | 3 | 1,3 |
| 5,3 | 2 | 1,2 |
| 7,2 | 5 | 2,1 |

Consequently none has four fixed-sign solutions. No coprimality of the **coefficients** and opposite bases was assumed; the full family theorem handles that issue.

## Sharp witness and the carried mark

Take cores 3 and 1 and prime drivers 2 and 5. One has s(3·2^a)=5·2^a−4 and s(5^b)=(5^b−1)/4. The meeting equation forces b≥1 and becomes

    2^(a+2) − 5^(b−1) = 3.

The three pairs (a,b)=(0,1),(1,2),(5,4) are the three meetings (3,5)→1, (6,25)→6, (96,625)→156. All six sources are distinct. The third uses 128−125=3, the exceptional difference in [Scott–Styer's fixed-sign Pillai theorem, Lemma 2.1](https://www.numdam.org/item/10.5802/jtnb.902.pdf). The sharp cap here comes from that Diophantine classification, not a finite exponent scan.

An exact compiler can still use two valuation guards. Given a minimum meeting (a₀,b₀), monotonicity means every later meeting has larger a and b. Subtracting the marked first meeting gives A p^a₀(p^h−1)=B q^b₀(q^j−1). Thus v_p(q^j−1)=a₀+v_p(A)−v_p(B), and v_q(p^h−1)=b₀+v_q(B)−v_q(A). These are simultaneous cross-order guards, not the single-prime minimum-exponent rule. Passing both guards does not replace the integer equality. The separation is the same one used by the [first-spill affine receipt](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md): a legal address and a genuine join are different tests.

## Finite replay of the family sign counts and the three aliquot witnesses

```js
const cases=[
 [3,2,1,1,2,[[0,0],[1,0],[1,1],[2,2]],2,2],
 [3,2,5,1,2,[[0,1],[1,0],[1,2],[2,1],[3,4]],1,2],
 [3,2,7,1,2,[[0,2],[2,0],[1,1],[2,3]],1,2],
 [5,2,3,1,2,[[0,0],[0,1],[1,0],[1,2],[3,6]],1,3],
 [5,3,2,1,1,[[0,0],[0,1],[1,1],[2,3]],1,2],
 [7,2,5,3,2,[[0,0],[0,2],[1,3],[3,9]],2,1]
];
for (const [p,q,c,A,B,pairs,plus,minus] of cases){
 const diffs=pairs.map(([a,b])=>A*p**a-B*q**b);
 if(diffs.filter(x=>x===c).length!==plus||diffs.filter(x=>x===-c).length!==minus)throw Error("sign");
}
const s=n=>Array.from({length:n-1},(_,i)=>i+1).reduce((a,d)=>a+(n%d===0?d:0),0);
for(const [a,b,y] of [[3,5,1],[6,25,6],[96,625,156]])if(s(a)!==y||s(b)!==y)throw Error("witness");
```

## A prime-2/odd-prime guard that cuts the cap to one

Let the towers be 2^a u and q^b v with u,v odd, q odd prime and q not dividing v. If u and v are both nonsquares, there is **at most one meeting**, and it must use a=0. For a≥1, σ(2^a u)=(2^(a+1)−1)σ(u) is even, so its aliquot value is even. On the other tower q^b v remains odd and nonsquare for every b, so σ(q^b v) is even and its aliquot value is odd. The excluded sources cannot meet. At a=0, strict monotonicity along the q-tower permits at most one b. The cap is attainable, for instance u=3, q=5, v=7, where the two cores both map to 1.

More generally, for a≥1 the aliquot value on the 2-tower is odd iff u is square. On the odd tower the aliquot value is even iff v is square and b is even. Thus a nonsquare u and square v force even b for every a≥1 meeting (the sharp three-meeting example has b=2 and 4 there). Square u and square v force odd b. This guard comes from σ parity and fixes a full exponent digit before a valuation or an integer comparison is needed. It is not a parity-only certificate for the remaining meetings.
