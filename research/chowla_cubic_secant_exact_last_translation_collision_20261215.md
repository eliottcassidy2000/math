# Exact last translation for cubic secant collisions

The [cubic Chowla secant model](https://github.com/eliottcassidy2000/math/blob/3fdaf7b525c87dac23825be770df8b0f8277795f/research/chowla_eisenstein_secant_first_switching_obstruction_20261215.md) marks edge {i,j} by its Eisenstein norm Q(i,j)=i²+ij+j². Unlike the quadratic model, the translation of the common source changes the register collisions. The previously stated safe bound t>L² for a window [t,t+L] can be sharpened to an exact last collision around L²/12. Near that last collision, the edge tensor can still lose one register while the switching-class support is already full.

## Result

Set U_num=L²−6L−4 for even L and L²−6L−7 for odd L. For integer L≥8 the largest nonnegative integer translation with any collision is
```
t_last = U_num/12                                    if 3∤L;
t_last = (U_num−8)/12                                if 3|L and L even;
t_last = max(U_num−32, L²−8L+3)/12                    if 3|L and L odd.
```
For L≤6 there is no nonnegative collision, and for L=7 the last collision is at zero.

Set V_num=L²−8L for even L and L²−8L+3 for odd L. For L≥10 and t>V_num/12 there can be **at most one equal-register pair**, always incident to the edge joining the endpoints of the window (i.e. one of the two edges is precisely that edge). Consequently every labelled switching class is supported in the independent-register model at this earlier threshold. No nonzero even-degree, even-register word can be made from a single two-edge pair. The quadratic gap cutoff and the earlier switching cutoff are about finite supports, not any claimed uniform Chowla frequency.

## Proof

Write s=i+j, d=j−i for 0≤i<j≤L. At translate t the norm is 3t²+3ts+(3s²+d²)/4. For fixed s the largest allowed d is min(s,2L−s); the smallest is 1 at odd s and 2 at even s. At equal s, distinct edges never collide. For two sums s<s', the positive meeting translation is
```
t = [Q(i,j) − Q(i',j')]/[3(s'−s)].
```
The minimum norm at sum s' increases strictly with s', since the increase in 3s'² dominates the change between 1 and 4 in the squared minimum gap. So for fixed s the largest positive *real* t uses s'=s+1 and the extreme gaps. Its numerator for 12t is
```
min(s,2L−s)² − 3(2s+1) − [1 if s is even, 4 if s is odd].
```
For s≤L it is increasing from s=5 onward, with earlier values negative; for s≥L it decreases. Its maximum is U_num at s=L. The largest value with s≠L is V_num at s=L−1 (the candidate L+1 is twelve less). A collision with s'−s≥2 costs at least twice the denominator, so t≤U_num/24.

For s=L and s'=L+1, integrality is exactly the mod-3 condition d²=d'² mod 3: the mod-4 condition follows automatically from the prescribed opposite parities. If 3∤L use d=L and the minimum d' immediately. If 3|L, keeping d=L requires the smallest allowed d' divisible by 3, which is 3 for L even and 6 for L odd. This loses 8 or 32 in the numerator. Decreasing d by at least two instead loses at least 4L−4, no smaller in the relevant ranges. For even multiples of three, V_num cannot beat that corrected maximum. For odd multiples of three, the neighboring candidate s=L−1 has numerator V_num=L²−8L+3, and is integral using its extreme d=L−1 and d'=1, since L−1 is a unit mod 3. This yields the displayed maximum. None of these last candidates can be beaten by nonconsecutive sums: the displayed answer exceeds U_num/24 for L≥8 (directly for L=8,…,12; for L≥13 use U_num/12−32/12>U_num/24). The small L values are checked directly in the replay.

Finally V_num/12 ≥ U_num/24 for L≥10, and any candidate at s=L with d≤L−2 loses at least 4L−4 in the numerator, putting it below V_num. Above V_num/12, a collision therefore requires the unique smaller-sum edge (0,L), and any partner is at the unique next sum L+1. Within that sum Q is injective, so at most one partner can match. This proves the switching statement. For instance L=32 has last collision at t=69, while every t>64 already has full switching-class support.

## Replay

```js
function cutoff(L){
 if(L<7)return -1;
 const even=L%2===0;const U=L*L-6*L-(even?4:7);
 if(L%3)return U/12;
 if(even)return (U-8)/12;
 return Math.max(U-32,L*L-8*L+3)/12;
}
function direct(L){
 let e=[],t=-1;for(let i=0;i<=L;i++)for(let j=i+1;j<=L;j++)e.push([i+j,i*i+i*j+j*j]);
 for(let a=0;a<e.length;a++)for(let b=0;b<a;b++){
  const d=3*(e[a][0]-e[b][0]),v=e[b][1]-e[a][1];
  if(d&&v%d===0)t=Math.max(t,v/d);
 }return t;
}
for(let L=1;L<=52;L++)if(cutoff(L)!==direct(L))throw Error([L,cutoff(L),direct(L)]);
```
