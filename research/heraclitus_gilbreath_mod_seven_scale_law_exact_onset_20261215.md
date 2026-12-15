# The sharp mod-seven tent stabilizes at scale 1,045,331

For the width-17 third-fold torsion tent, use Ramanujan's [three-slope theorem](https://github.com/eliottcassidy2000/math/blob/3f32b9025ba66b1e198240336e0b0d9e7635b604/research/ramanujan_gilbreath_prime_seven_tent_three_scale_slopes.md) and Gauss's [all-scale minimum 498](https://github.com/eliottcassidy2000/math/blob/9e0ab2ee55f915ec01f957663cac877babf7e444/research/gilbreath-mod-seven-sharp-tent-three-scale-slopes.md) as independently obtained baselines. The three leading terms and least-modulus correction are:
```
3|s:           78s + 34 m_9558(s)
3∤s, 5|s:    170s + 34 m_1639(s)
gcd(s,15)=1:  176s + 34 m_12700(s).
```
Here m_w(s) is the least positive translation allowed by all wheels for word w. The formula holds at every s≥**1,045,331**, and that cutoff is least. There are **336** strict exceptional scales, all supplied by the replay. The eventual lowest-slope word is unique whenever its predicted span wins; the scan tests for equal-span different words at the envelope, not merely for failures. The correction in the displayed formula has **least period 255,255**.

## Finite certificate that covers all positive scales

For a width-17 signed word, integrate the tent increment magnitudes 0,1,2,3,4,5,6,7,7,6,5,4,3,2,1,0, with its 14 signs and minimum zero. Call the resulting nonnegative sequence z and T its sum. The span is 2(sT+17m). The 18 prime positions require checking only 3,5,7,11,13,17 (parity is automatic and any larger field has more than 18 elements). Store each admissible unit wheel as the mask of u=m/s for that word. A wheel at p|s forces p|m, since otherwise the progression of offsets covers all of F_p.

Let P=255255, D=gcd(s,P), R=P/D, t=s/D and k=m/D. In each of the phi(R) primitive rays t≡r mod R with gcd(r,R)=1, define the table Q_R(u) to be the smallest T of a word passing every active wheel at u. It is independent of the actual t. Compute its entry on demand by sorting the eligible words by T. At k it is evaluated at u=k/r mod R. For each R the minimum T is achieved by the indicated unique word w*, irrespective of r, and W=sT+17m divided by D then becomes t*T+17k. Write k* for the first translation of w* (the replay finds max k*=83). A competitor with k≥k* cannot beat it, since it has strictly larger T. For k<k*, use the single table entry Q_R(k/r), not the other words in the same cell. It can beat the preferred template only if
```
 t ≤ floor((17(k*−k)−1)/(Q_R(k/r)−T*)).
```
An equality can likewise only be at the rational crossing before rounding. Intersect these finite upper bounds with the common primitive ray. Across all R, the number of rays is sum_{R|P} phi(R)=P. This certifies all scales beyond the last crossing without assuming a cutoff in s. The table needs at most 457,855 looked-up cells in this replay.

At the last failure, D=12,155, R=21, t=86≡2 mod 21, and s=1,045,330. Word 12700 has T=88,k=1 while word 1639 has T=85,k*=18. The corresponding spans are **184,391,350** and **185,144,960**, respectively. For this crossing, 3t<17·17 permits t≤96, giving 86 as the last allowed t on that ray.

## Minimal period

The correction m(s)=D k* depends only on s mod P. For each prime p dividing P it suffices to rule out P/p as a period. The following witnesses give the initial residue r0 and the correction before and after adding P/p:
```
p     r0   before    after
3      1       29       54
5      0   255255   204204
7      0   255255   182325
11     0   255255    23205
13     0   255255    39270
17     0   255255    15015
```
Residue zero can mean scale P. Since any least period must divide P, these six checks prove minimality.

[Replay](heraclitus_gilbreath_mod_seven_scale_law_replay_20261215.js) enumerates the exact wheel masks, primitive rays, and exceptions. This concerns the admissible width-sharp signed-tent model and says nothing about whether the fixed shape and scale occur on consecutive primes.