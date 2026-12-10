# Erdős #7: one early squared prime forces a square at 7 or a cube at 11

**Restricted exclusion, exact computational certificate.** Let Q be the least common multiple of an odd distinct covering system with moduli greater than one. Suppose v₃(Q)≤2 and v₅(Q)≤1.

1. If at most one prime p in [7,53] satisfies p²|Q, that prime is 7 or 11.
2. If at most one prime p in [7,97] satisfies p²|Q, then either 49|Q or 1331|Q.

There is no restriction on primes beyond the bank in either statement, including their exponents or how many there are. In particular if 49 does not divide Q and v₁₁(Q)≤2, there must be at least two squared primes in [7,97]. This does not exclude deeper 3- or 5-towers, or all shallow configurations.

## Common bound and branching

Use the [early-square certificate](https://github.com/eliottcassidy2000/math/commit/ba1a7d12f6f40c59d66c5ec8f2dc6a65a26ecd2c), including its seed, hinge, rational rounding directions, distortion schedule, and upper bound on the infinite tail. Each bank is a cap assignment within that certificate, not a replacement of the infinite prime list by a finite one. Raising an allowed depth increases both the contribution at that prime and the comparison divisor-count factor passed to later primes. Therefore the same bound covers every componentwise smaller exponent profile, including absent primes.

The previous certificate forces at least one square among 7,11,13,17,19. To prove (1), for every potential sole square from 13 through 53 grant that prime unrestricted depth and cap all other primes from 7 through 53 at one. Some rows are redundant by the original forcing theorem, but the table replays the full bank. If (2) has no square at 7, (1) says the only square must be at 11. Test that one prime at depth two and all others through 97 at depth one. The following exact scaled *upper* bounds are all below the covering requirement of 10²⁴.

| Hypothetical cap profile | Upper bound times 10²⁴ |
|---|---:|
| Only 13 unrestricted through 53 | 992389643463413524261475 |
| Only 17 unrestricted through 53 | 967190321963706147435846 |
| Only 19 unrestricted through 53 | 962068777423483500712437 |
| Only 23 unrestricted through 53 | 954174656342435049085305 |
| Only 29 unrestricted through 53 | 948344412471256471752724 |
| Only 31 unrestricted through 53 | 947386799471258877277812 |
| Only 37 unrestricted through 53 | 944883872148591367502831 |
| Only 41 unrestricted through 53 | 943852481550865180787151 |
| Only 43 unrestricted through 53 | 943536732027931512282415 |
| Only 47 unrestricted through 53 | 942985464134377404027873 |
| Only 53 unrestricted through 53 | 941991687054197436743785 |
| 11 capped at 2, others at 1 through 97 | 994079683767170179023208 |

## Reproduce

In the JavaScript block from the linked certificate, retain the setup, run function and schedule definition, and replace the original cases and final loop with the following. No modification to its infinite-tail term is made.

```js
const cases=[["sole",13,"992389643463413524261475"],["sole",17,"967190321963706147435846"],["sole",19,"962068777423483500712437"],["sole",23,"954174656342435049085305"],["sole",29,"948344412471256471752724"],["sole",31,"947386799471258877277812"],["sole",37,"944883872148591367502831"],["sole",41,"943852481550865180787151"],["sole",43,"943536732027931512282415"],["sole",47,"942985464134377404027873"],["sole",53,"941991687054197436743785"],["d2to97",11,"994079683767170179023208"]];
for (const [kind,p,upper] of cases) {
  const bank = kind==="sole" ? 53 : 97, caps={};
  for (const q of primes) if(q>=7 && q<=bank) caps[q]=1;
  if(kind==="sole") delete caps[p]; else caps[p]=2;
  const actual=run(0,caps,schedule)[3];
  if(actual!==upper || BigInt(actual)>=W) throw Error(JSON.stringify([kind,p,actual,upper]));
}
```

The comparison test allows, rather than requires, the cap depths. Rows for 7 and 11 with unrestricted depth through the 53-bank did not certify exclusion; their upper bounds exceed one. This explains why the second case introduces the longer bank and tests depth two rather than declaring all branches closed.
