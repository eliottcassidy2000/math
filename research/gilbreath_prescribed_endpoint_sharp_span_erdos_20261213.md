# Endpoint heights change the sharp Gilbreath cooling span

**PROVED** for absolute-difference words; applies to abstract integer and real shelves, not to the supply of drivers on prime diagonals.

Extend [Shannon's endpoint-zero clock](https://github.com/eliottcassidy2000/math/blob/569fbccf2853e5676dbb147d1c212d3da5b9e3e8/research/shannon_gilbreath_exact_endpoint_zero_uniform_cap_clock_20261213.md). Prescribe the final values A and B at the oriented endpoints of an input interval, with 0≤A,B≤H, and cap the whole output by H. Use exactly t≥1 nonnegative folds f_c(x)=|x−c|.

**Sharp maximum input length.** The largest possible length is
```
(2^t−2)H + A + B .
```
Just before the last fold about c, the image of the interval lies in [c−H,c+H] and its endpoints are at distances A and B from c. The preceding t−1 folds give a continuous broken line of slope magnitude one, with at most 2^(t−1) pieces. If there is only one piece its variation is at most A+B. Otherwise the first piece varies by at most H+A, the last by at most H+B, each interior piece by at most 2H. The variation equals the input length. This proves the upper bound.

To attain the bound, apply the descending dyadic word (2^(t−1)H,…,H) on [0,2^t H]. Its image is [0,H]. Its outputs at both endpoints are H; within H of either endpoint, the output drops at unit speed as one moves inward. Indeed after the first reflection, those two end strips coincide at the top of [0,2^(t−1)H]; every remaining fold subtracts its driver there. Trim H−A from the left and H−B from the right. For an interval starting at a≥0, translate this trimmed restriction back to that starting point by changing only the first driver, to a+2^(t−1)H−(H−A), which is nonnegative. Other drivers are unchanged. The integer version on the full integer interval has the same maximum whenever a,H,A,B are integers: folds have integer breakpoints, so a cap on the integer points bounds the real linear interpolation.

**Single parity shelf.** Suppose integer inputs are a,a+2,…,a+L, and the prescribed nonnegative A,B have the same parity p, with A,B≤H for integer H. Let H_p be the greatest integer ≤H of parity p. The exact maximum length is
```
(2^t−2)(H_p+1) + A + B .
```
The shelf outputs all have parity p and thus are at most H_p. Every point of the real interval is within one of a shelf point, so the 1-Lipschitz fold word satisfies the real bound H_p+1. Conversely use the integral dyadic construction at cap H_p+1; the length is even and the output parity is p on all marked points, rounding the cap back to H_p. If two endpoint heights have different parity a single parity shelf can never realize them.

**The maximum is not a feasibility inequality.** For two real folds the exact feasible lengths are
```
[ |A−B|, 2H−A−B ]  union  [ A+B, 2H+A+B ] .
```
To see this, if the first fold does not turn inside the input, its image length is unchanged and the final fold implies L∈{|A−B|,A+B}. If the first fold turns inside, its endpoints become u=c±A,v=c±B and its image is [0,max(u,v)], so its length is L=u+v and the final cap requires 0≤c≤H. With both plus signs this gives the upper interval; both minus signs give the lower interval, since c≥max(A,B). Mixed signs yield subintervals of the upper interval. Conversely choose c and the indicated sign pair, and fold initially about a+u, where the input ends at a+u+v. Thus with A=B=H>0 one has L=0 or 2H≤L≤4H; no positive length smaller than 2H is possible in two folds. Three folds can realize every L between |A−B| and A+B: put v=(A+B−L)/2, first fold about the point whose endpoint distances are A−v and B−v, then fold about a cap C≥max(A−v,B−v) and finally about C+v. The latter two folds translate the first image up by v.

This is the marked-height boundary of the clock: endpoint values can buy extra span, but even exact maximal span and parity do not certify a shorter prescribed instance. The archive analogues are the [dyadic triangle-flux towers](https://github.com/eliottcassidy2000/math/commit/5c16844e8dfbd541e0af2b78175ab8fa3c3aef77), which double a scale, and the [one-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md), which keeps a numerical mark separate from local agreement. The needed prime-side result would have to deliver an actual driver word, not merely match either bound.

## Rigidity at the longest span

Assume H>0, t≥2. The sharp word is unique on the given oriented input interval, and is exactly the trimmed dyadic word above. This extends [Euler's endpoint-zero rigidity](https://github.com/eliottcassidy2000/abstract-structures/commit/d59b0622185dfbd2ff5eb064ec8fa42aca7b2168).

At equality the pre-last map has the full 2^(t−1) pieces. Every previous fold must therefore split every incoming piece *strictly in its interior*. The first segment always begins decreasing, and the last ends increasing: both slopes hold after the first fold; at each later strictly splitting fold the two end values are on its high side, so the two orientations persist. The pre-last map consequently has a first valley, a last valley, and as many alternating extrema as the length proof permits. At equality every internal extremum is at c−H or c+H according to its type. The last pre-last fold makes an actual zero in the interior, so c−H=0 and the last driver c=H. The pre-last cap is now 2H; the first and last length equalities force its endpoint values to be H+A and H+B. The length is exactly the sharp length for these new marks at cap 2H with t−1 folds. Induct back to one fold, where the marked length A+B forces its crease at distance A from the left endpoint. The same argument gives uniqueness on a maximal single-parity shelf by passing to its effective real cap.

## Integer replay

```js
function f(x,w){for(const c of w)x=Math.abs(x-c);return x}
let checked=0
for(let t=1;t<=6;t++)for(let H=0;H<=8;H++)for(let A=0;A<=H;A++)
for(let B=0;B<=H;B++)for(let rail=0;rail<2;rail++){
 if(rail&&(A+B)%2)continue
 const p=A%2,K=rail?H-((H-p)%2)+1:H
 const L=(2**t-2)*K+A+B,a=5
 const w=Array.from({length:t},(_,i)=>2**(t-1-i)*K)
 w[0]+=a-(K-A)
 if(f(a,w)!==A||f(a+L,w)!==B)throw Error('mark')
 for(let x=a;x<=a+L;x+=rail?2:1)if(f(x,w)>H)throw Error('cap')
 checked++
}
for(let H=1;H<=6;H++)for(let A=0;A<=H;A++)for(let B=0;B<=H;B++)
for(let L=0;L<=4*H;L++){
 const expected=(L>=Math.abs(A-B)&&L<=2*H-A-B||L>=A+B&&L<=2*H+A+B)
   &&(L+A+B)%2===0
 let found=false
 // Integer witnesses suffice on the permitted parity. Outside-turn folds can be translated to a boundary.
 for(let c=0;c<=L;c++)for(let d=0;d<=5*H;d++)
   if(f(0,[c,d])===A&&f(L,[c,d])===B&&
      Array.from({length:L+1},(_,i)=>f(i,[c,d])).every(z=>z<=H))found=true
 if(expected!==found)throw Error('two-fold length')
}
console.log({checked})
```
