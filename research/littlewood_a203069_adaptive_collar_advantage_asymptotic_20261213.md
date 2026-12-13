# How the value of adaptive A203069 collar queries decays

In the exact CRT model, condition on the eleven-prime core surviving. Querying a prime reports left collar, right collar, or no hit. Let F_n and A_n be the best fixed and adaptive probabilities of certifying both collars with at most n distinct queries. Then the adaptivity gap has the sharp scale
```
A_n − F_n = Θ(1/(n(log n)^2)).
```
Writing C_L,C_R for the two single-collar failure constants of the [full wheel](https://github.com/eliottcassidy2000/math/commit/611209bf6c632befe0d53fc07d65486d84290b3e), the quantitative bounds are
```
C_L+2C_R ≤ liminf n(log n)^2 (A_n−F_n)
         ≤ limsup n(log n)^2 (A_n−F_n) ≤ 3(C_L+C_R).
```
The approximate endpoints are 3.74 and 7.69. This is about certificate queries, not the frequency of actual prime tuples. It complements the [exact small-budget Bellman values](https://github.com/eliottcassidy2000/math/commit/c2ac12fbd17eeb9763beaa6efb57263aa7e44551).

## Inventory and the fixed optimum

The only informative one-sided primes are 17 and 23 (left) and 13 (right). The informative primes of either type are 11,19,29,31,37,41,43,47 and every larger prime. This follows by checking primes through 47; above 48 the eleven core positions and the two collar positions are distinct. Let q_j order either-sided primes by increasing number of surviving residues (eventually just prime order). At such a prime w_j denotes the chance of hitting each particular collar, so w_j=1/(q_j−11) for q_j>48. The [prime number theorem for the n-th prime](https://arxiv.org/abs/1203.5413) gives w_(n+c)~1/(n log n) for any fixed c. The fixed one-sided survival factors are u_L=(1−1/7)(1−1/12)=11/14 and u_R=1−1/3=2/3.

For a fixed choice of one-sided primes, the other slots can be filled by the strongest either-sided primes. Replacing a weaker either-sided prime by a stronger one cannot hurt: conditional on exactly one collar remaining from all the other probes, the hit probability rises; otherwise neither prime changes success. For all sufficiently large n, *every optimal fixed menu includes all three one-sided primes*. If one is missing, remove the weakest either-sided query and compare the alternatives on the same remaining menu. The missing one-sided prime adds its fixed hit probability times the probability of exactly its collar missing. By Mertens, that probability is asymptotic to a positive constant divided by log n, uniformly over the finite choices of one-sided subset. The joint-missing probability is O(log^−2 n). The weakest either-sided query adds only O(1/(n(log n)^2)). The exchange is strictly profitable for large n. This identifies F_n as the success probability for the three one-sided primes and q_1,…,q_(n−3).

## An adaptive policy that realizes the lower bound

Query the first n−3 either-sided primes. If both collars are missing, spend the final three queries on the fixed menu's remaining one-sided primes. If both are already certified, stop.

If only left is missing, keep 17 and 23 and use q_(n−2) instead of 13. If only right is missing, keep 13 and use q_(n−2),q_(n−1) instead of 17 and 23. Relative to F_n, the resulting increases are respectively
```
P(only L missing at prefix) · u_L · w_(n−2)
P(only R missing at prefix) · u_R · [1−(1−w_(n−2))(1−w_(n−1))].
```
The prefix single-missing probabilities are asymptotic to C_L/(u_L log n) and C_R/(u_R log n). Indeed adjoining the one-sided factors gives the full-wheel marginal failures, and simultaneous failure is only O(log^−2 n). Hence the displayed increases sum to (C_L+2C_R+o(1))/(n(log n)^2).

## An upper bound for every adaptive policy

The [online rank matching and thinning argument](https://github.com/eliottcassidy2000/math/commit/c2ac12fbd17eeb9763beaa6efb57263aa7e44551) simulates every n-query policy on a finite inventory: all three one-sided primes and the strongest n either-sided primes. The full fixed menu of size n+3 can reveal the whole inventory and can only gain certificates relative to a simulation that thins some hits. Thus A_n≤F_(n+3).

Going from F_n to F_(n+3) adds three frontier either-sided primes. With Q an existing fixed menu, adding one either-sided prime with hit chance w for each collar improves the success probability by exactly w P_Q(exactly one missing). This latter probability is asymptotic to (C_L+C_R)/log n on all three menus. Summing gives the asserted upper constant. In particular adaptive and fixed rules have the same leading unresolved mass (C_L+C_R)/log n, but the adaptive improvement remains strictly positive on the much smaller scale proved here.

## Replay: finite prime type inventory

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const row=P.map(p=>{
 const R=Array.from({length:p},(_,r)=>r).filter(r=>B.every(b=>(r+b)%p!==0));
 return [p,R.length,+R.includes(36%p),+R.includes(34%p)];
});
if(String(row.filter(([,d,l,r])=>l+r===1))!=="13,3,0,1,17,7,1,0,23,12,1,0")
 throw Error("unexpected one-sided inventory");
if(String(row.filter(([,d,l,r])=>l+r===2).map(([p])=>p))!=="11,19,29,31,37,41,43,47")
 throw Error("unexpected either-sided inventory");
console.log(row);
```
