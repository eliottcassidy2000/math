# Large prime factors recover half the roots missed by modular palettes

**Proved, for each fixed positive center C with D=2C nonsquare.** In every fixed residue class modulo q, at least half its roots up to M, minus O_{C,q}(M/log M), are isolated in the actual square-sum port graph on roots through M. Therefore a periodic independent palette of density β improves to an actual port bank of density at least (1+β)/2−O_{C,q}(1/log M). The [private-leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) then gives
```
H_C(r) ≤ (2/(1+β))² r² + O_{C,q}(r²/log r).
```
In particular, using the [center-23 palette](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) gives coefficient at most (10780/9573)² < 1.269, and the [center-three palette](https://github.com/eliottcassidy2000/math/blob/1011c6fd233840b2e4a5e4d8ba90584c4d1376c0/research/square_sum_subdivided_star_fixed_center_three_36_over_25_20261214.md) gives 144/121 < 1.191. These are upper bounds, not asserted optima.

## No physical partner for a root with a prime factor above 3M

Write F(t)=t²−D and require F(t)>0. If t has a partner s≤M at square z²=t²+s²−D, then
```
F(t)=(z−s)(z+s),    F(t)/(3M)<z−s≤√F(t)≤M.
```
The strict lower bound uses z+s≤(√2+1)M<3M. If p>3M divides F(t), the divisor z−s cannot contain p, so z−s≤F(t)/p<F(t)/(3M), a contradiction. This certifies isolation against all roots at the given cutoff, not just roots in the same residue class. No claim of isolation at later cutoffs is needed.

## Chebyshev's log budget in each progression

Fix a residue a modulo q. Discard the bounded set of roots with F(t)≤0 or invalid port labels. The logarithmic mass of the values F(t) for the remaining t≤M in the class is
```
Σ log F(t) = (2M/q) log M + O_{D,q}(M).
```
This follows from log F(t)=2log t+O_D(t^−2) away from finitely many t and partial summation on the progression. We bound the log mass from p≤3M by (M/q)log M+O_{D,q}(M). For p not dividing 2Dq, write ρ(p)=1+χ_D(p), where χ_D is the fixed nonprincipal quadratic character of Q(√D). For each k≥1, Hensel gives ρ(p^k)=ρ(p), and CRT gives
```
# {t≤M: t≡a mod q, p^k | F(t)} ≤ (M/q) ρ(p)/p^k + O(ρ(p)).
```
Only k≤2log M/log p contribute. The total error weighted by log p is O(log M · π(3M))=O(M). The k≥2 main terms are O_q(M), and the k=1 main terms follow from the prime number theorem in fixed progressions, in the form
```
Σ_{p≤3M} (1+χ_D(p)) log p/p = log M+O_D(1).
```
For each of the finitely many bad primes p|2Dq, the count of root classes mod p^k is bounded in k: after k>v_p(D), either there are no solutions or the square valuation is forced and the remaining unit square equation has at most four roots, with a fixed multiplicative factor from the valuation. Ignoring the progression for that prime gives a total O_D(M+log M). Thus the primes above 3M account for at least (M/q)log M−O_{D,q}(M). Each root can contribute at most 2log M, so at least M/(2q)−O_{D,q}(M/log M) of these roots are isolated by the previous test. This is the log-budget mechanism of the [Chebyshev–Hooley method](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6028-11511_2006_Article_BF02395047.pdf); it needs no critical-scale divisor asymptotic.

Take all palette roots and add the isolated roots from each omitted residue class. The leaf-transfer loss is smaller than M/log M, and taking M=2r/(1+β)+O_{C,q}(r/log r) with sufficient constant gives the height claim. The cutoff gap matters: at twice-square centers F(t) factors into two linear terms and the large-prime detector is empty for large M. The argument leaves open whether a positive proportion of the omitted roots are incident to actual edges asymptotically. It is compatible with the [almost-linear matching result](https://github.com/eliottcassidy2000/math/blob/main/research/square_sum_nonsquare_center_balanced_matching_secondary_height_20261214.md).

## Finite hostile check

At M=1200, compared each flagged root against all other roots for centers 2, 3, 23, 50, 51. The respective flag counts were 0, 619, 531, 0, 580; no flagged root met another root. Replay:

```js
const M=1200, N=M*M, lp=new Uint32Array(N+1);
for(let p=2;p<=N;p++) if(!lp[p]) for(let j=p;j<=N;j+=p) lp[j]=p;
const sq=new Set(Array.from({length:Math.ceil(Math.sqrt(2)*M)+1},(_,i)=>i*i));
for(const [C,expected] of [[2,0],[3,619],[23,531],[50,0],[51,580]]){
 let found=0;
 for(let t=1;t<=M;t++) if(t*t>2*C && lp[t*t-2*C]>3*M){
  found++;
  for(let s=1;s<=M;s++) if(s!==t && sq.has(s*s+t*t-2*C)) throw Error([C,s,t]);
 }
 if(found!==expected) throw Error([C,found]);
}
```
