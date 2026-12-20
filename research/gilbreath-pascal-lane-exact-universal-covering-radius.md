# Exact universal covering-radius ceiling for consecutive Pascal lane charges

The [cap-width curve and triangular ceiling](./shannon-gilbreath-exact-pascal-cap-width-curve-and-ceiling.md) bounds a sequential stage j>0 by requiring max(j+B−1,2(B−1)) time. This can be sharpened *without a prime baseline*: calculate the exact best possible worst-case charge at each consecutive window length. The result is a tiny recursion on two distances, not a census of codewords.

Let C_j(L) be the binary code on time points t=0,...,L−1 spanned by the columns binom(t,k) mod2 for 0≤k<j. Let v_j be the next column. The worst guaranteed number of ones after the j unknown parity bits are chosen is the distance to C_j. The maximum over every possible baseline is the covering radius R(j,L). The answer is independent of the starting time of the window: the integer binomial translation matrices are unit triangular, so the first j columns span the same code after any translate, and the next column changes only by a lower-column combination.

## Exact two-distance theorem

For every baseline word x, take the pair of distances (d(x,C_j), d(x,C_j+v_j)). The **componentwise maximal attainable pairs** are exactly
[
 (l,R),(l+1,R-1),\ldots,(R,l).
]
In particular R is the covering radius. Write the two endpoints as P(j,L)=(l,R).

- P(0,L)=(0,L). If j≥L, P(j,L)=(0,0).
- Split L into L_e=ceil(L/2) and L_o=floor(L/2). Let (a,b)=P(floor(j/2),L_e) and (c,d)=P(floor(j/2),L_o).
- For even j>0, P(j,L)=(a+c,b+d).
- For odd j, let T=a+b+c+d and r=floor(T/2). Then P(j,L)=(r−1,r) if both b−a and d−c are odd, and (r,r) otherwise.

**Proof.** Lucas's formula splits the Pascal matrix by even and odd time slots. For even j=2q, the two branches are independent C_q codes, and the next column shifts both by v_q. Thus pair distances add, and the two diagonal Pareto intervals add exactly.

For odd j=2q+1, the branches share the one extra top coefficient. For child pairs (A,B),(C,D), the new pair is
[
 (\min(A+C,B+D),\min(A+D,B+C)).
]
All these operations are monotone in each child distance, so dominated pairs can be discarded. On the child frontiers, put x=A−B, y=C−D; the new pair is ((T−|x+y|)/2,(T−|x−y|)/2). The x and y variables run through symmetric step-two intervals of widths b−a and d−c. If both are even choose x=y=0; if precisely one is odd choose that coordinate ±1 and the other zero; if both are odd choose x=y=1 or x=−y=1. In the last case at least one of |x+y|,|x−y| must be ≥2, so these two choices dominate every other choice. This proves both the exact attainable frontier and the recurrence by induction. The base cases follow from the empty and full codes.

## Sharp per-window bound and improved universal schedule ceilings

For each j>0 choose the least L such that R(j,L)≥B−1, using monotonicity in L. These are exact optimal local window lengths across all baselines. A common-deadline sequential schedule can do no better than the sum of such lengths; simultaneous attainment by one nonlinear ancestry is not asserted. Keep the same first-stage B−1 charge and starting depth 16.

| B | Earlier universal ceiling | New universal ceiling | Completion depth at new ceiling | Next-stage minimum length |
|---:|---:|---:|---:|---:|
|8192|286|286|4677361|16383|
|4096|573|573|4689362|8191|
|2048|1146|1146|4690837|4095|
|1024|2040|1870|4692160|3071|
|512|2552|2382|4691133|3071|
|256|2808|2702|4690551|3071|
|128|2936|2878|4690235|3071|
The actual widths 266,497,876,1418,2026,2483,2758 from the prime ancestry remain below these tighter ceilings. In particular cap 128 has only 120 further lanes available to any possible baseline using this sequential schedule. The 3071 next-stage plateau is a dyadic covering-radius effect, not a property of primes.

For smaller caps the universal limits for B=64,32,16,8,4,2 are respectively 2970, 3017, 3041, 3053, 3059, 3062. The exact local theorem explains why the bare triangular count is not the full obstruction.

## Executable replay

```js
const memo=new Map;
function profile(j,L){if(j===0)return [0,L];if(j>=L)return [0,0];let key=j*10000000+L;if(memo.has(key))return memo.get(key);let [a,b]=profile(j>>1,(L+1)>>1),[c,d]=profile(j>>1,L>>1),out;if(!(j&1))out=[a+c,b+d];else{let r=Math.floor((a+b+c+d)/2);out=[r-(((b-a)&1)&&((d-c)&1)?1:0),r]}memo.set(key,out);return out}
function need(j,B){if(j===0)return B-1;let lo=Math.max(j+B-1,2*(B-1))-1,hi=lo+1;while(profile(j,hi)[1]<B-1)hi*=2;while(lo+1<hi){let m=Math.floor((lo+hi)/2);if(profile(j,m)[1]>=B-1)hi=m;else lo=m}return hi}
let rows=[];for(let B of [8192,4096,2048,1024,512,256,128,64,32,16,8,4,2]){let t=16,j=0;for(;j<10000;j++){let L=need(j,B);if(t+L>4692519)break;t+=L}let prev=0,k=0;for(;k<10000;k++){let L=k?Math.max(k+B-1,2*(B-1)):B-1;if(prev+16+L>4692519)break;prev+=L}rows.push([B,j,t,need(j,B),k]);}
if(JSON.stringify(rows)!==JSON.stringify([[8192,286,4677361,16383,286],[4096,573,4689362,8191,573],[2048,1146,4690837,4095,1146],[1024,1870,4692160,3071,2040],[512,2382,4691133,3071,2552],[256,2702,4690551,3071,2808],[128,2878,4690235,3071,2936],[64,2970,4690055,3071,3000],[32,3017,4689928,3071,3032],[16,3041,4690561,3070,3048],[8,3053,4690573,3063,3056],[4,3059,4690228,3063,3060],[2,3062,4689469,3063,3062]]))throw Error("ceiling");
```

An independent exhaustive check of all 90 pairs 1≤L≤12,0≤j≤L computed every attained pair of coset distances and agreed with the exact frontier (not merely its maximum).

## Transfer dictionary

- A Ferrers staircase separates by parity into two smaller staircases, but an odd dimension introduces exactly one shared top column. The two-distance frontier keeps this seam while discarding all dominated information.
- The K4/XOR tournament mark is the odd recurrence: its two possible couplings are the concordant and discordant pair sums. Neither scalar minimum alone survives subsequent composition.
- The absolute-shtuka gluing atlas's comparison principle is literal here: the shared bit is retained until the overlap is minimized. No multiplication of independent best-case bounds is assumed.

This is an exact theorem about all binary baselines of one stage, and a stronger universal ceiling for the chosen sequential certificate. It does not assert a prime-gap counterexample at that ceiling or settle Gilbreath.
