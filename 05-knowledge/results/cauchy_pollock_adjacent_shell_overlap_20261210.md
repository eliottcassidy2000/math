# The first overlapping Pollock shells have a periodic arithmetic correction

Prescribe the ordinary tetrahedral index total Σx_i=5(M−1). For z_i=x_i+1−M, on Σz_i=0 put A=Σz_i²/2 and B=Σz_i³/6. The excess above 5T_(M−1) is n=MA+B, where T_x=binom(x+2,3). A target is counted here if one **common integer** A gives a real nonnegative witness and a joint (A,B) witness over every Z_p. This is not integer representability and does not compare different index totals.

Let w(u)=u^(3/2)/√10 and R₀=(√10 M/2)^(2/3). Suppose R₀≤R and w(R)≤(1−ε)M for a fixed ε>0, with R an integer. In the contiguous excess interval 0≤n≤MR, the number of same-shell admissible targets is

    δ · 4 R^(5/2)/(5√10) − ρ(M) J(M,R) + O_ε(R^(5/2−1/72)),
    J(M,R) = ∫₀ᴿ (2w(u)−M)_+ du
           = 4(R^(5/2)−R₀^(5/2))/(5√10) − M(R−R₀).

Here δ=0.11240433489111366… is the [one-shell all-prime density](https://github.com/eliottcassidy2000/math/blob/6b0deef8c6ef567b0522c73a4ddca3cf994c8a61/05-knowledge/results/cauchy_pollock_all_prime_balanced_shell_sieve_20261210.md). The two-shell density ρ is a rational-valued periodic function of M modulo 693. It ranges from **0.01022772673077…** (e.g. M≡22) to **0.01324544189292…** (e.g. M≡105), so the independence value δ²=0.01263473450231… is neither a uniform upper nor a uniform lower bound. This identifies a genuinely varying local correction once the real envelopes overlap.

## First-overlap geometry

The real shell at integer A has |B|≤w(A), attained throughout the interval by connectedness of the quadratic sphere and the two-value cubic extremum. For these A the nonnegative index constraint is automatic for sufficiently large M. Conversely a nonnegative real witness in 0≤n≤MR has n≥(2/3)MA because z_i≥1−M. Hence A≤3R/2. The lower envelope MA−w(A) increases throughout that range for large M, and at A=R+1 it exceeds MR since w(R+1)≤(1−ε/2)M. Thus there are no additional A>R. The right edge of the last shell cuts off at most O(M) candidates; there is no loss at the lower edge, apart from adding the balanced point.

Each width is strictly less than 2M; more importantly two labels at distance at least 2 have sum of half-widths strictly less than 2M and cannot meet. There are therefore no triple intersections. Adjacent labels A and A+1 refer to (A,B) and (A+1,B−M). Their intersection has B between M−w(A+1) and w(A), provided the band is nonempty. Replacing w(A+1) by w(A) and changing the continuous cutoff by one unit costs O(R^(3/2)) in area, by the derivative bound w'(u)≪√R. Thus J is exactly the leading intersection area. Inclusion–exclusion stops after pairs in this window.

## Count the local intersections at the shared residue

Set I_p to be the established joint moment support and μ_p its Haar measure. The relevant measure is

    ρ_p(M) = Pr[(a,b)∈I_p and (a+1,b−M)∈I_p],
    ρ(M) = ∏_p ρ_p(M).

Only the nine primes from the one-shell theorem matter. Write q=9 at p=3 and q=p otherwise in the odd-prime rows. For each M mod q, let c count points in both primitive bands in (Z/q)². Let e count admissible partners of a deep recursive origin, testing (1,−M) and (−1,M). Set e=0 where there is no descent. Then

    ρ_p = c/q² + e μ_p/p⁵.

Indeed the two origin branches cannot occur simultaneously because the A coordinates differ by 1. At p=3 a descended original point is (0,0) modulo 9, and at other recursive odd primes the same holds modulo p. Its neighbor is not in the origin branch, so the appropriate one of the two finite primitive tests is necessary and sufficient. Each origin branch has measure μ_p/p⁵. This makes the formula exact using only the [odd-prime image](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb) and [ternary chart](https://github.com/eliottcassidy2000/math/commit/cb14c141da46d9e51135bff4fda839282a5ed645).

| p | c, indexed by M mod q | e, same order |
| --- | --- | --- |
| 3 | 11,10,10,11,10,10,11,10,10 | 2,1,0,2,0,0,2,0,1 |
| 5 | 17 always | 0 |
| 7 | 35,31,32,33,33,32,31 | 2,2,1,2,2,1,2 |
| 11 | 101,101,102,102,101,103,103,101,102,102,101 | 0 |
| 13 | 161 always | 0 |
| 19,23,47 | p²−2 | 2 |

The table is an exhaustive finite formula; its primitive predicates and replay are below. In particular the factors at 5 and 13 are constant, so 693=9·7·11 is already a period. The minimum and maximum of the full product are the products of the respective local extrema, since the three nonconstant factors have pairwise coprime periods and are positive. CRT attains the stated examples.

At 2 exactly one label is odd. If E is the even label, then for the even-first orientation the odd branch requires B_even≡M+E/2 mod 2; for the even-second orientation it requires B_even≡M+E/2−1 mod 2. Exactly one orientation accepts each even admissible pair, independent of M. Both orientation identifications preserve the full target Haar measure (translate by (1,−M) for the second). Thus ρ₂=μ₂−1/4=91/372, since the odd-A branch of [the dyadic image](https://github.com/eliottcassidy2000/math/commit/d44f7e9ed037da838d850ac1b729bc27da001928) has measure 1/4. This argument handles the singular dyadic branches without needing to enumerate them.

## Uniform truncation and the effective count

The one-shell proof brackets I_p by cells of size p^-t with total uncertainty O(p^-t/4). Translating this bracket by (1,−M) leaves the uncertainty unchanged; intersecting doubles it at most. Thus at t_p=floor(log R/(18 log p)), the CRT modulus Q≤R^(1/2) gives a bracket of total density ρ(M)+O(R^-1/72), uniformly in M. In the overlap region the lower and upper B graphs are both monotone (in opposite directions). In a residue pair modulo Q the number is its area divided by Q² up to O((R+M)/Q+1), by rounding each vertical count and comparing the sum of vertical lengths with its integral. Summing over at most Q² classes costs O(Q(R+M)+Q²)=O_ε(R²). The one-shell term has the same power-saving error by the preceding result. Combining the geometry, the intersection area and CRT gives the stated count. None of these estimates implies even one new unrestricted representation; it quantifies same-shell obstructions before the actual integer search.

## Three fresh archive transfers

- [June symbolic forbidden-arc pair overlaps](https://github.com/eliottcassidy2000/math/commit/8b91b76dffff2af54812bbaf29d01a5851d4f1b2): count the first offset overlap explicitly and identify when pairwise inclusion–exclusion really stops. Here the interval geometry guarantees this stop.
- [October coupled Collatz readers](https://github.com/eliottcassidy2000/math/commit/27d1d417b484c98277164b60c6775e0511c9cc94): both views read a shared tape. Here the two Pollock shells read the same residue, so separate local densities are not a valid product at one prime.
- [November switching-class parity derivative](https://github.com/eliottcassidy2000/math/commit/ba1067fda490e6138b81d7cef2455f50f657b7a5): use a parity change between orientations instead of counting all classes anew. Here opposite orientations exchange the two binary gates, killing the dependence of the factor at 2 on M.

Finite local census and extremal-residue replay (local tables exact; final decimals for illustration):
```js
const mod=(a,p)=>(a%p+p)%p;
const f=(p,a,b)=>{
 if(p===3){const x=a%3;return (!x&&(mod(2*b-a+5,9)===0||mod(2*b+a-5,9)===0))||(x===1&&(b===1||b===8))||(x!==0&&b%3===0);}
 if(p===5)return a!==0||b===0;
 if(p===7)return (a!==0||b!==0)&&!([0,3,5,6].includes(a)&&[2,5].includes(b));
 if(p===11)return a===0||mod(b*b-3*a*a*a,p)!==0;
 if(p===13)return a!==0||![2,3,10,11].includes(b);
 return a!==0||b!==0;
};
const tables={};
for(const p of [3,5,7,11,13,19,23,47]){
 const q=p===3?9:p;
 const T=[];
 for(let M=0;M<q;M++){
  let c=0;for(let a=0;a<q;a++)for(let b=0;b<q;b++)c+= +(f(p,a,b)&&f(p,(a+1)%q,mod(b-M,q)));
  const e=[3,7,19,23,47].includes(p)?+f(p,1,mod(-M,q))+(+f(p,q-1,M)):0;
  T.push([c,e]);
 }
 tables[p]=T; console.log(p,p>13?[...new Set(T.map(x=>x.join()))]:T);
}
const delta=0.11240433489111366,mu={3:45/121,7:13720/16806};
for(const p of [19,23,47])mu[p]=(1-1/p**2)/(1-1/p**5);
function rho(M){
 let r=91/372;
 for(const p of [3,5,7,11,13,19,23,47]){
  const q=p===3?9:p,[c,e]=tables[p][M%q];r*=c/q**2+(e===0?0:e*mu[p]/p**5);
 }
 return r;
}
let min=[1,0],max=[0,0];
for(let m=0;m<693;m++){const r=rho(m);if(r<min[0])min=[r,m];if(r>max[0])max=[r,m];}
console.log(min,max,delta**2,rho(0),rho(1));
```
