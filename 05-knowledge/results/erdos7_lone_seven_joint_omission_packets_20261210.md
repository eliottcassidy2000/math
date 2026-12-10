# The lone-seven branch forces 15 early primes, or 18 at depth two

December 10, 2026. Let \(Q\) be the lcm of a hypothetical finite covering by distinct odd moduli greater than one, with \(v_3(Q)\le2,\ v_5(Q)\le1\), and at most one square among the primes from 7 through 131. [The lone-eleven exclusion](erdos7_lone_eleven_unrestricted_excluded_131_20261210.md) forces the sole squared prime in that bank to be 7. [The compulsory prefix](erdos7_lone_seven_compulsory_prime_prefix_20261210.md) then gives every prime from 7 through 31, or through 43 when \(v_7(Q)=2\).

The new result is that **at least 15 primes from 7 through 131 divide \(Q\)**, and **at least 18** do if \(v_7(Q)=2\). More precisely, in addition to the corresponding prefix, \(Q\) must meet every one of the seven disjoint groups in its column:

| No further cap at 7 | \(v_7(Q)=2\) |
|---|---|
| 37, 97 | 47, 131 |
| 41, 73 | 53, 113 |
| 43, 67 | 59, 89 |
| 47, 61 | 61, 83 |
| 53, 59 | 67, 73 |
| 71, 79, 83, 89 | 71, 79, 97 |
| 101, 103, 107, 109, 113 | 101, 103, 107, 109 |

No condition is imposed on primes past 131. This is a joint necessary condition for the lone-7 branch, not an exclusion of the branch or a proof of Erdős #7.

## The allowed-prime functional is supermodular

Here is the mathematical reason to retain whole omission groups instead of adding separate certificates. With caps and one distortion schedule fixed, the unrounded hinge upper bound is a sum over allowed primes \(p\) of increasing convex functions \(f_p(V_p)\), averaged over a coupling in which each earlier allowed prime contributes its independent stochastically dominating factor \(U_q\ge1\), and \(V_p\) is the product of those factors. This is exactly the coupling of the [shallow 3×5 hinge certificate](erdos7_forced_early_square_shallow_erdos_20261210.md). As a function of the *allowed set*, this bound is monotone and supermodular. Indeed, adding one factor \(u\ge1\) gives increment \(f_p(uv)-f_p(v)\), increasing in \(v\) by convexity and monotonicity. The new prime's own stage is also increasing in the earlier allowed set. Pointwise coupling, expectation and sums preserve the inequality; the infinite tail is handled by monotone limits of the nonnegative stages. Thus deletion savings are submodular, so simply adding full-system single-deletion savings can overstate how much a pair of deletions saves.

For a fixed omitted group use the inherited exact replay, removing all its stages and all its later divisor factors together. The same capped-factor law applies, and no weight was dropped without the original first/third-moment charge. The unrestricted tail estimate remains valid since every tested omitted prime is below \(10^5\). Equivalently these impossible omission groups are a finite hypergraph on prime labels. The absent primes must avoid containing any of its hyperedges; packing disjoint hyperedges yields the above lower bound on present primes, without declaring any member of a pair individually compulsory.

## Exact replay

Copy the setup and run function from the shallow hinge certificate, replacing the stage condition `pp!==missingPrime` by `!missingPrime.includes(pp)`. Do not change the tail constant or the roundings. Then replace the case loop by this one. The total is in units \(10^{-24}\) and includes the infinite tail.

~~~js
const override={7:330,11:280,13:310,17:310,19:310,23:350,29:290,
                31:330,37:330,43:370,47:330};
const cases=[
 [0,[37,97],"989970349459478393921469"],
 [0,[41,73],"989094946391024585787707"],
 [0,[43,67],"988754912924612614221147"],
 [0,[47,61],"992097059114352007948367"],
 [0,[53,59],"999864206725248309077025"],
 [0,[71,79,83,89],"977322920429029358815344"],
 [0,[101,103,107,109,113],"998231199549090762109918"],
 [2,[47,131],"992002051071190976541104"],
 [2,[53,113],"998114805109534266990150"],
 [2,[59,89],"997785702385990057502973"],
 [2,[61,83],"997059056165548249021281"],
 [2,[67,73],"997243679479028801791578"],
 [2,[71,79,97],"979391865986594821409502"],
 [2,[101,103,107,109],"986468646802307780768168"]
];
for(const [depth,omitted,expected] of cases){
 const caps=Object.fromEntries(primes.filter(q=>q>=11&&q<=131).map(q=>[q,1]));
 if(depth)caps[7]=depth;
 const row=run(omitted,caps,p=>override[p]??schedule(p));
 if(row[3]!==expected||BigInt(row[3])>=W)throw Error(JSON.stringify(row));
 console.log(JSON.stringify(row));
}
~~~
