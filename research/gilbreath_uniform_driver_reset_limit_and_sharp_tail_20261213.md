# The uniform reset clock has a limit law and a bounded mean correction

Start from [Littlewood's exact expected reset recurrence](https://github.com/eliottcassidy2000/math/commit/178dee1945fae447e0b00339dc2c243ceb514802) and the [marked four-height driver](https://github.com/eliottcassidy2000/math/commit/6d944c042397a425704c0f570272df763e7c5ad6). A full reset means forgetting every initial height in 0,…,H except its parity, under an independently uniform driver on 0,…,H. The image remains an integer interval. The marked four-vertex XOR chart tracks which starting parity is which after a fold; it does not reveal the interval diameter, which is the separate integer state here.

Let T_H be the tick count of the full reset. We obtain:
- E T_H = κ(H+1) − Θ(1), rather than an error growing like a square root. Exact interval arithmetic gives 2.33619621406 < κ < 2.33619621422.
- T_H/(H+1) converges in law to the absorption time of a specific continuous-time decreasing Markov chain started from infinity, with mean κ.
- The limiting survival probability is asymptotic to C∞e^(−t), with an explicit recursion and 1≤C∞≤23/4. It is not the same exponential law as a fixed eligible pair.

## Mean correction: two telescoping barriers

Write E T_H=(H+1)e_H and δ_d=e_(d+1)−e_d. The earlier recurrence is δ₁=1 and
```
δ_d = (1/d) sum_(ceil(d/2)≤i<d) δ_i .
```
Use the comparison sequences a_d=1/[d(d−1)] and b_d=1/[(d+1)(d+2)], d≥2. For d≥3,
```
(1/d) sum a_i = (1/(ceil(d/2)−1) − 1/(d−1))/d ≥ a_d,
(1/d) sum b_i = (1/(ceil(d/2)+1) − 1/(d+1))/d ≤ b_d .
```
The first is equality at odd d; the second is equality at even d. Since δ₂=1/2, induction gives a_d≤δ_d≤6b_d. Hence for H≥2,
```
1/(H−1) ≤ κ−e_H ≤ 6/(H+1).
```
Multiplying by H+1 yields the bounded, strictly positive mean correction.

For a much sharper certificate choose N≥3. On the block N≤d≤2N−2 take any A≤min δ_d/a_d and B≥max δ_d/b_d. The same induction works from 2N−1 onward, since ceil(d/2)≥N. The two telescoping barriers give
```
e_N+A/(N−1) ≤ κ ≤ e_N+B/(N+1).
```
The BigInt replay at N=262,144 yields A>2.58866982 and B<2.58872908. It bounds the tick correction between 2.58866982 and 2.58872908 for every H≥N. These are uniform bounds, not a claim that the correction coefficient itself has a limit.

## Entrance law and exact tail coefficient

At diameter d, a driver only moves the diameter if it chooses a strictly interior offset i, 1≤i<d. Every one of those offsets has probability 1/(H+1), independently of location. Its new diameter is max(i,d−i). Consequently use a separate rate-one Poisson process for each positive integer offset i, applying the same update whenever i<d, and ignoring the other marks. In finite d, only finitely many processes can matter, and d decreases to one. In each marked process the update map on the diameter is monotone (if i≥d it leaves d unchanged). With common clocks, continuous reset times R_d increase with the starting d. Their means are e_d (the same jump equations, with rate d−1). Hence R_d increases to a finite R∞ almost surely with mean κ.

Poissonizing the discrete driver at overall rate H+1 gives the same diameter process, since each of its interior offsets has rate one in every state. Equivalently attach independent mean-1/(H+1) exponential interarrival times to the discrete ticks until reset. The difference from T_H/(H+1) has mean zero and second moment E T_H/(H+1)^2≤κ/(H+1). This proves the asserted convergence in law. In the continuous coupling E|R∞−R_H|=κ−e_H=O(1/H).

The last positive diameter before reset is **always 2**. Let S_d be the time to reach 2. The final waiting time is independent Exp(1). Write C_d=E exp(S_d), C₂=1. At diameter d≥3 the first holding time is Exp(d−1), and each interior offset is equally likely. The exponential moment of that holding time is (d−1)/(d−2). Therefore
```
C_d = sum_(1≤i<d) C_max(i,d−i) / (d−2).
```
In particular C₃=2 and C₄=5/2. The increment η_d=C_(d+1)−C_d obeys η_d=(C_d−C_ceil(d/2))/(d−1), by subtracting the two successive interior sums. For d≥6 the sequence 1/[(d+3)(d+4)] is a supersolution for the increment averaging rule: for even d the ratio of the averaged value to the sequence is d(d+4)/[(d−1)(d+6)]≤1, and odd d can only lower the sum relative to the even-endpoint expression. The base d=6,…,10 gives η_d≤(45/2)/[(d+3)(d+4)]. Induction from d=11 and telescoping give C∞≤C₆+(45/2)/9=23/4. The hitting times S_d also increase under the common clock, and their moment tends to C∞. Thus R∞ has the law of S∞ plus an independent Exp(1), and
```
lim_(t→∞) e^t Pr(R∞>t) = C∞ .
```
Condition on S∞ to verify the limit: the late term e^t Pr(S∞>t) is at most the vanishing exponential-moment tail. This retains the whole interval history, unlike merging one fixed pair.

The same coefficient controls the finite tick chain: the last clock is geometric with survival q^t where q=1−1/(H+1); the exponential-moment calculation for earlier levels now uses q^(−1) per tick and still has factor (d−1)/(d−2) exactly. For starting diameter d≤H the limit of Pr(T>t)/q^t is C_d, and the ratio is at most C_d for every t. These claims concern an independently uniform driver, not a distribution or reset guarantee on actual prime gaps. The [actual-prime dyadic reset packet](https://github.com/eliottcassidy2000/math/commit/783d3bf55d4f2e32a23e9fee1967b82b3d0c6542) is a different kind of evidence: one exact reset word, not random forcing.

## Certified arithmetic

Units are 10^−30 and division is outward rounded. The finite prefix and the barrier constants suffice to certify both endpoints of the κ bracket.

```js
function cert(N){
 const Q=10n**30n,L=[0n,Q],U=[0n,Q];
 let A=null,B=0n;
 for(let j=2;j<=2*N-2;j++){
  const d=BigInt(j), a=Math.ceil(j/2)-1;
  const l=(L[j-1]-L[a])/d,u=(U[j-1]-U[a]+d-1n)/d;
  L.push(L[j-1]+l);U.push(U[j-1]+u);
  if(j>=N){
   const low=d*(d-1n)*l, high=(d+1n)*(d+2n)*u;
   if(A===null||low<A)A=low;if(high>B)B=high;
  }
 }
 const lo=L[N-1]+A/BigInt(N-1),hi=U[N-1]+(B+BigInt(N))/BigInt(N+1);
 return {N,Q:String(Q),A:String(A),B:String(B),eLo:String(L[N-1]),eHi:String(U[N-1]),kLo:String(lo),kHi:String(hi)};
}
console.log(cert(262144));

```
