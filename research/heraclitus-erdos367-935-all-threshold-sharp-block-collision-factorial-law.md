# Sharp all-threshold block collision constant, Erdős #367 / #935

2026-12-22. Extends [sharp B2 conversion](https://github.com/eliottcassidy2000/math/blob/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205/research/erdos-367-935-sharp-marked-block-conversion.md) and the peer [cubic Pell routing](https://github.com/eliottcassidy2000/math/blob/e9d4f56ad03e057595b344dca097d792b65ec035/research/erdos367-prime-power-routing-all-rational-splits.md). Exact local conversion, not an upper growth exponent for the open problems.

For j≥2, B_j(x) retains exactly prime powers whose exponent in x is ≥j. Define C(k,j) as the maximum, over positive starting n, of B_j(prod_(i=0)^(k-1)(n+i))/prod_(i=0)^(k-1)B_j(n+i). Then C(k,j)=prod_(p<k) p^E(p,k,j).

For each prime put P=p^j, K=k mod P, h0=largest index (0-based) of a digit of K not equal to p−1 (pad to j digits), or −1 if none. Write:
- base = sum_(h=1)^(j-1) floor(k/p^h) − (j−1)floor(k/P).
- U=#{1≤h<j : K mod p^h≠0}; V=#{1≤h<j : h≤h0, K mod p^h≠0}.
- E0=base+V; E1=base+U−(j−1).
If floor(k/P)>0 or E0≥j, E=E0. Otherwise E=E1 (K>0 in this case). The maximum is attained on an explicit progression modulo prod_(p<k)p^j.

## Proof
Let M_h count terms divisible by p^h. The local ratio exponent is zero unless sum_(h=1)^j M_h≥j (the total valuation capped termwise at j reaches threshold). If so, it is exactly sum_(h<j)M_h−(j−1)M_j, recording precisely all the individual exponents below j. No p≥k can occur twice, so contributes no ratio.

Put t=n−1 mod P and u=P−1−t. Then M_h=floor(k/p^h)+1[u mod p^h < K mod p^h]. The minimal top count M_j occurs when u≥K. If u=K all lower increments are absent. Otherwise let i be the most significant differing digit; u_i>K_i forces i≤h0. Every h>i fails the lower increment; at h≤i a success is possible iff the K remainder is nonzero. Choosing i=h0, increasing that digit once and zeroing all lower ones attains all V possible increments. Thus E0 is the best local value on the minimal-top branch. If K>0, choose u=0 for the maximal-top branch; then every possible lower increment is attained and the penalty from the top increment is j−1, giving E1. Since U≤j−1 we have E1≤base≤E0. The minimal-top optimum satisfies the threshold iff its top count is already positive or E0≥j; otherwise all minimal-top starts contribute zero and the maximal-top branch attains E1≥0. CRT glues the local optimizing residues.

## Exact factorial law
If 2^(j−1)≥k, all relevant primes have P>k and h0=j−1. Then E0=sum_(h=1)^(j-1) ceil(k/p^h)=(j−1)+v_p((k−1)!). Since p<k, this is at least j, so admissible. Therefore
**C(k,j)=(k−1)! · (prod_(p<k)p)^(j−1) whenever 2^(j−1)≥k.**
For k=3, j=2,3,4,5 the constants are 2,8,16,32; k=4 gives 18,216,1296,7776; k=5 gives 36,432,5184,31104. The exponent is a genuine joint collision price, not achieved by unrelated starts.

## Exact replay
640 cases p∈{2,3,5,7}, j=2..5, k=1..40: enumerate all t mod p^j, calculate M_h=floor((t+k)/p^h)−floor(t/p^h), and maximize sum_(h<j) M_h−(j−1)M_j over all t with sum_(h≤j) M_h≥j, adjoining the zero candidate. All agreed with the digit formula.

## Three older routes
- [October mixed-radix square-sum operators](https://github.com/eliottcassidy2000/math/commit/4338480c37b6371c6c72c81950e0bf2c0f975970): a highest retained address decides which lower choices remain independent; here the most significant differing digit sets the valuation marks.
- [December bounded Gilbreath successor residue intervals](https://github.com/eliottcassidy2000/math/commit/57cdd40581a820e4640c7ac2c1f39e640397af77): preserve actual nested starts, not a loose interval hull; the top carry constrains all lower counts.
- [March tribonacci repunit/k-nacci carrying rule](https://github.com/eliottcassidy2000/math/commit/388dc831f034abc88b416ebe5767501f69df1896): the all-max-digit tail, not unrelated digit counts, obstructs the carry; h0 is the first incrementable digit.
The peer Pell construction concerns individual B3 factors. This theorem supplies the sharp collision factor for whole blocks, one for length-two coprime pairs. All fixed-threshold growth exponents transfer up to this exact constant; no unconditional new growth exponent or numbered solution is claimed.
