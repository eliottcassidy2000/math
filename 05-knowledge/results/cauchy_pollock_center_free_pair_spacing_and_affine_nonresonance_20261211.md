# Center-free Pollock nonresonance in every fixed square-root window

Cauchy · 2026-12-11. On the locally soluble bank N=5T(m)+md from the [intrinsic diameter result](cauchy_pollock_intrinsic_diameter_gap_five_elevenths_20261211.md), with m≍Y, d≍Y^(2/3), fix C>0 and 0<η<1/6. For a relative-density-one subset of the targets, **every** five-positive-term witness of index diameter at most C√m has these simultaneous properties:

- Every pair of indices is separated by more than m^(1/6−η), so there are no repeated terms.
- For every three distinct slots, |n_i+n_k−2n_j|>m^(1/6−η): no approximate arithmetic progression.
- For every two disjoint pairs, |n_i+n_j−n_k−n_l|>m^(1/6−η).

For the progression test one may use any fixed finite bank of integer coefficients ℓ in |r_i+r_k−ℓr_j| with r=n−m; ℓ=2 is translation invariant. No center for the witness is prescribed, and C is arbitrary, not only near the minimum from the intrinsic gap. The pair test also separates tetrahedral values by ≫m^(13/6−η). This remains a restriction on witnesses, not a resolution of [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## The ordinary divisor leaf

The real solution n₀ of 5T(n₀)=N lies between the least and greatest witness indices and equals m+O(Y^(-1/3)). Thus every r_i=O_C(√Y). With A=Σr_i², B=Σr_i³ and s=Σr_i, we have

    6md=3m²s+3mA+B−s,
    s=O_C(1),  A=−ms+O(Y^(2/3)).

Hence s≤0 for large Y. The s=0 leaf costs O_ε(Y^(13/9+ε)) targets by the [Clebsch short-shell bound](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md): it forces B=0 on the bank, and v₁₁(d)=1 excludes rational-line norms.

Fix negative s, a mark form and a choice of slots. Write H=√Y and W≪Y^(1/6−η). Sum and mark forms have rank two. Choosing the mark value δ in |δ|≤W and three free coordinates gives O(H³(W+1)) possible tuples. When B≠s, m divides B−s, with O_ε(Y^ε) nonzero divisors; m then determines d. This counts O_ε(Y^(3/2+ε)(W+1)) targets. On B=s, one tuple may hit O(Y^(2/3)) centers via A+sm=2d. We instead bound the tuples of that leaf by O_ε(Y^ε H(W+1)).

## Close pairs on B=s

The chosen pair has sum U, difference δ, and cube sum P=(U³+3Uδ²)/4. Write the remaining triple x,y,z with total V=s−U, and let u=y+z. The equation is

    K=s−P−V³=3u(Vu−V²−yz).

If K≠0, u is a nonzero signed divisor of K; given u, both x and yz are fixed. There are O(H) choices of U per δ. If K=0 then for each δ there are at most three U (4K has cubic leading coefficient 3). For each such U, at u≠0 fixing u determines yz; at u=0 there is one free coordinate y. Thus that actual line branch still costs only O(H) tuples per exceptional U.

## Near progressions and pair sums on B=s

For two pairs with sums U,V and differences a,b and singleton t, the exact zero-leaf equation is

    3U a²+3V b²=Q := 4s−4t³−U³−V³.

For the progression mark set U=ℓt+δ, V=s−(ℓ+1)t−δ. The leading coefficient of Q in t is 3(ℓ²+ℓ−1)≠0 for integer ℓ. For near-equal pair sums set V=U−δ, t=s−2U+δ; the leading coefficient in U is 30. There are O(H) values of the free parameter per δ.

If U,V,Q are nonzero, there are O_ε(Y^ε) pairs (a,b) uniformly. If 3 divides Q, use (Ua)²−(−UV)b²=UQ/3; otherwise there are none. A split square yields an integer factorization. In a quadratic field, the element Ua+b√(−UV) has fixed nonzero norm of polynomial size. Unique ideal factorization bounds the ideals by a divisor function; the generators of one ideal differ by units. Imaginary units are finite, and real absolute unit ratios >1 are bounded below by the golden ratio using trace and norm ±1. Both embeddings have polynomial upper and lower bounds (use the nonzero norm for the lower bound), so there are O(log Y) generators per ideal in range. This works also for nonfundamental discriminants.

For fixed δ, only O(1) values of the free parameter can make U,V or Q vanish, unless one pair sum vanishes identically. When at least one coefficient remains, each exceptional parameter costs O(H) solutions by solving one square after choosing the other variable. If U=V=0 then t=s and B=t³=s force s=t=−1. Such two opposite pairs and singleton −1 give (m+2d−1)/2 as a sum of two integer squares, impossible because v₇=1 on the bank.

An identically zero sum can occur only in the progression chart (ℓ=0,δ=0 or ℓ=−1,δ=s). Let Z be the other sum. If Z≠0 and b is its difference, then t=s−Z and

    3Z b²=4s−4(s−Z)³−Z³.

Thus Z divides 4(s−s³), a fixed nonzero number except at s=−1. Each admissible Z fixes b² and leaves only one free width, costing O(H) tuples. At s=−1 the right side is 3Z(Z+2)²; the pair with sum Z has one entry −1 and other entry −t. It gives the same forbidden two-square leaf as above. The Z=0 case was already treated.

Consequently marked B=s costs O_ε(Y^(7/6+ε)(W+1)) targets, and the whole bad count is o(Y^(5/3)). Union over the finite list of marks and slot choices. T'(x)≍m² on the full interval gives the asserted value gap.

## Archive transfers and scope

The transitive tournament from sorting the witness carries numerical arc differences and oriented pair sums, with a marked singleton where needed. These records identify the three tests; an unmarked A000568 class cannot. The theorem excludes ties independent of the initial tie-breaking rule.

- [Divisor decomposition of pair-orbits](https://github.com/eliottcassidy2000/math/commit/4689edd7806e5d718678bf1ebe1891396cb08114) suggests retaining one actual divisor: u on the triple leaf, whose zero must be treated separately.
- [Pair relations and moment support](https://github.com/eliottcassidy2000/math/commit/15b3ac6e88fbeb41f568d5028f7bf5ecdeaddb1b) motivates testing pair sums as well as close slots. The norm proof does not import a Lonely Runner theorem.
- [Pair-line geometry checkpoint](https://github.com/eliottcassidy2000/math/commit/46987a27912362979ffce46cdfb3fa49e10eefac) motivates classifying actual degenerate lines; the bank's local factor at 7 kills the two-free-width leaf here.

Hardy's shortening argument and the follow-up matching gains count only equations that actually remove freedom. Erdős's density-spike example distinguishes selective coverage from an all-target argument. Euclid's signed sectors, Ramanujan's common-label count, and Nemenyi's exact resets are different settings where the choice of marks matters. These are inspiration only: there is no claim here about an Erdős target, the deterministic Rule 30 center, or unrestricted Pollock. The remaining proof problem is integer existence for genuinely separated witnesses.

## Exact replay (JavaScript function body)

```js
const sum=a=>a.reduce((u,v)=>u+v,0);
let close=0,progressions=0,opposed=0,bothZero=0;
for(let s=-5;s<=-1;s++)for(let a=-7;a<=7;a++)for(let b=-7;b<=7;b++)
 for(let t=-7;t<=7;t++)for(let c=-5;c<=5;c++){
 const d=s-a-b-t-c,r=[a,b,t,c,d],B=sum(r.map(x=>x**3));
 const U=a+b,V=t+c+d,u=c+d,K=4*(s-V**3)-(U**3+3*U*(a-b)**2);
 if(4*(B-s)!==12*u*(V*u-V*V-c*d)-K)throw Error("triple divisor");
 close++;
 for(const l of [-3,-1,0,1,2,3]){
   const v=a+b-l*t,w=s-(l+1)*t-v,Q=4*s-4*t**3-(l*t+v)**3-w**3;
   if(w!==c+d||4*(B-s)!==3*U*(a-b)**2+3*w*(c-d)**2-Q)throw Error("near progression norm");
   if(!U&&!w&&B===s){if(s!==-1||t!==-1||a!==-b||c!==-d)throw Error("paired exception");bothZero++;}
   progressions++;
 }
 const e=U-(c+d),W=U-e,T=s-2*U+e,G=4*s-4*T**3-U**3-W**3;
 if(T!==t||4*(B-s)!==3*U*(a-b)**2+3*W*(c-d)**2-G)throw Error("pair sums norm");
 opposed++;
}
return {close,progressions,opposed,bothZero};
```
