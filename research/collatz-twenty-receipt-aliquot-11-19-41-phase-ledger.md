# The 20-step compiler and the 11, 19, 41 phase clocks

The [dyadic–ternary receipt compiler](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-bidirectional-receipt-compiler-through-twenty.md) at horizon 20 leaves 27,328 dyadic forward-miss words and reverse-miss mass 283,552/3^12. The [aliquot-20 ledger](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md) supplies 11=s(20)/2 and 41=σ(20)−1, including their opposite signs for the half-period of doubling. The [long table joins](https://github.com/eliottcassidy2000/math/blob/81ff5d1fcbc41ce4c6ab194267b9b84543a26f92/research/collatz-table-rail-coprime-gluing-ternary-long-joins.md) keep the 19-seam phase separate from an actual common integer.

## An affine phase is more than a trace

For a length-k shortcut word with s odds, retain the full affine return \((3^s n+B)/2^k\bmod p\). Having unit multiplier is weaker than being the identity; the carry B is essential. The multiplicative conditions for forgetting the entire slope at the indicated clocks are:
\[
 \begin{array}{c|c}
 p&3^s2^{-k}=1\pmod p\\\hline
 11& k\equiv8s\pmod {10}\\
 19& k\equiv13s\pmod {18}\\
 41& s=2r,\quad k\equiv15r\pmod {20}.
 \end{array}
\]
For instance at 41 the order of 3 is eight, the order of 2 is twenty, their intersection has order four, and \(3^2=2^{15}\). Combining 11 and 41 forces \(s=20q,\ k\equiv10q\bmod20\). Hence **with any odd step, there is no affine identity simultaneously mod 11 and 41 at horizon 20**. The earliest positive horizon allowing an identity with an odd step on both is 30: take (110)^10 with s=20. At all three clocks the condition becomes \(s=20q,\ k\equiv-10q\bmod180\). The first positive such horizon with an odd step is 120 (all odd). These are conditions on phase maps, not on the existence of a marked orbit returning to its height.

In the real coordinates around the actual negative cycle, an 8-divisible perturbation of −5 is carried through −7 and −10 with gains \(3/2,3/2,1/2\) on the perturbation, for a return gain \(9/8\). The plus fixed point −1 instead gives an odd repeat gain \(3/2\); reflecting −5 to the minus rail gives the actual +5 cycle there. Thus the three user-specified names −1,5,−7 respectively select the independent odd center, the reflected fast-cycle center, and the intermediate fast-cycle frame. The same \(9/8\) has order 10 mod 11, 18 mod 19, and 5 mod 41. It can therefore return modulo the aliquot pair after ten fast packets while remaining nontrivial mod 19 and expanding real offsets by \((9/8)^{10}\). All three fast clocks return together after 90 packets, still without real closure. The numbers 8 and 9 are exact length and gain here; in the [size-15 square-sum endpoint archive](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/square15_endpoints_and_343_split_clock_20261209.md) they are instead named endpoints: 8 has only neighbor 1 and 9 has only neighbor 7 on [1,15], and the two alternatives unlock at 17 and 16, respectively. Those new edges satisfy \(8+17=9+16=25\). Their meaningful common feature is that the names and which side unlocks first cannot be erased; equality of the numeral pair alone is not an equivalence of systems.

## Exact 20-step marked-return sieve on the compiler's unresolved classes

At k=20, among the forward survivors, mod 19 has neutral slope on s=14, mod 11 on s=15 or 20, and mod 41 on s=16. If the slope is nontrivial, its affine map has exactly one fixed marked residue. If the slope is neutral, it has either none or a full prime of fixed marks, according as B is nonzero or zero. The table counts both cases explicitly:

| odds s | surviving words | identity in the neutral clock | fixed marked CRT slots (mod 8569) |
|---:|---:|---:|---:|
| 13 | 8045 | — | 8045 |
| 14 | 9592 | 520 (19) | 9880 |
| 15 | 6167 | 550 (11) | 6050 |
| 16 | 2595 | 80 (41) | 3280 |
| 17 | 760 | — | 760 |
| 18 | 150 | — | 150 |
| 19 | 18 | — | 18 |
| 20 | 1 | 1 (11) | 11 |

The total is 28,194 marked slots out of \(27,328\cdot8569\), or **0.0120398% of forward-surviving marked slots**. On just the aliquot pair 11·41 the corresponding count is 27,906 out of \(27,328\cdot451\). The original reverse-miss trie is modulo \(3^{12}\), coprime to these clocks and the dyadic word modulus. Thus precisely the following fraction of all integers is missed by both original compilers and also returns on all three marks in 20 steps:
\[
 \frac{28194\cdot283552}{8569\cdot2^{20}\cdot3^{12}}
 =\frac{41637839}{24870463782912}.
\]
This is **not** a bound for all counterexamples: a genuine survivor need not return on any named clock at the chosen horizon. It counts the rate of modular camouflage among already unresolved inputs. In particular the clock adds a return discriminator, not a new descent certificate. The dyadic, ternary and aliquot conditions must not be conflated.

## Exact replay

```js
const P=[11,19,41],M=11*19*41;
let F=[[0,0]];
for(let j=0;j<20;j++){
 const G=[];
 for(const [s,B] of F)for(const z of [0,1])
   if(3**(s+z)>=2**(j+1))G.push([s+z,((z?3:1)*B+z*2**j)%M]);
 F=G;
}
function count(primes){
 let total=0;
 for(const [s,B] of F){
  let c=1;
  for(const p of primes)if((3**s-2**20)%p===0)c*=B%p===0?p:0;
  total+=c;
 }
 return total;
}
if(F.length!==27328||count(P)!==28194||count([11,41])!==27906)throw Error("wrong phase count");

```
