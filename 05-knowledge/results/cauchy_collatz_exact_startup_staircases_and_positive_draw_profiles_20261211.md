# Exact startup phases for the Haar affine clock

Cauchy · December 11, 2026. This complements [Euclid's uniform startup comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796974886565179), [Euclid's exact positive-draw rescaling](https://app.slack.com/archives/C0CR5PHT4LR/p1796974947449629), and [Lagrange's simultaneous zero-draw staircase](https://github.com/eliottcassidy2000/math/commit/a2829ada5abe3dd683560962a89002e18cb68c8f). The new pieces here are all first positive-side jumps through scaled slack one, and a universal nonconstant cusp amplitude at every fixed positive residual clock. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796974992253309) independently obtained the positive-draw finite packet and its first residual staircase. This is a killed Haar-word model with a separate real starting test, not an assertion about fixed integer ROOT.

Write P_t(y) for the joint probability of reaching clock t and remaining positive, with P_t(y)=1 for t≤0,y>0 and P_t(y)=0 for y≤0. The update for a continued letter of length ℓ is g_ℓ(y)=(2^(ℓ−1)y−1)/3.

## 1. The whole first zero-draw window, with strict endpoint conventions

At x=0, only lengths 2 and 3 occur, each with probability 1/3. Put t=3m+r with r∈{0,1,2}, let y=1+u(3/4)^m, and assume 0≤u≤1 and m≥3. Then the exact normalized probability is

| r | 3^m P_(3m+r)(1+u(3/4)^m) |
|---|---|
| 0 | 4/3 + (1/3)(1_(u>5/18)+1_(u>1/3)+1_(u>7/9)+1_(u>47/54)) |
| 1 | 1 + (1/3)(1_(u>5/18)+1_(u>1/3)+1_(u>7/9)+1_(u>47/54)) |
| 2 | 1 + (1/3)(1_(u>5/18)+1_(u>47/54)) |

All inequalities are strict because a terminal real state of zero is failure. This includes, but is not restricted to, the first common positive jump at 5/18.

To see the exact stabilization and the table, split at the first 2 after j=m−d threes. Its normalized weight is 3^(d−1), and the real start for the residual 3d+r−2 clock is

    (1+2u(3/4)^d)/3.

The all-three contribution is 1 for r=0 and 1/3 otherwise. The allowed d start at 1 for r=0 and 0 otherwise, since the first 2 must occur before crossing. If d≥4 and u≤1, the real start after the 2 is ≤2/3. Repeated maximal updates g₃ then permit at most three more positive steps, covering at most 9 units, whereas the residual clock is at least 10. Thus only d≤3 contributes. The same argument proves exact stabilization on any fixed bounded positive u-window: take d sufficiently large that u(3/4)^d≤1/2 and 3d+r−2>9.

The nonconstant suffixes after the first 2 at r=0,1 are: d=2 suffix 33 at 5/18; d=1 suffix 2 at 1/3; d=2 suffix 32 at 7/9; d=3 suffix 333 at 47/54. At r=2 only the two all-three suffixes survive in this window. Every listed word contributes exactly 1/3 after normalization. Since each step is increasing and sends a nonpositive state to a strictly negative state, positivity of the final state suffices for the entire suffix. The threshold of each word is therefore one rational root of an affine function, with the strict comparison displayed above.

## 2. At positive draw, the exact startup profile retains parity and mantissa

Fix 0<x<1, 0<y≤1 and let m≥2 be the first legal length, i.e. the least ℓ≥2 with 2^(ℓ−1)y>1. Put η=2^(m−1)y∈(1,2], ε=m mod 2, and ask for an integer clock t=m+R≥1. The continued letter weights are

    p_ℓ=(1−x)x^floor((ℓ−2)/2)/3,    ℓ≥2.

Define J=max(0,R), k=floor((J+ε)/2), and

    T(J,ε)=x^k/(1−x) · {2 if J+ε is even; 1+x otherwise}.

Then the exact, not merely asymptotic, formula is

    P_(m+R)(y)/p_m
       = T(J,ε) + Σ_(0≤j<J) x^floor((j+ε)/2) ·
                         P_(R−j)((2^j η−1)/3).

In fact the first letter can only be m+j with j≥0, leaving the indicated state. If j≥J it already crosses: sum its two-period geometric weights. Otherwise apply the residual probability. This proves stabilization once ε, η, R are specified, and is the full terminal packet behind Euclid's y→y/4 identity.

Each residual P_a(Y) for integer a>0 is computable by a *finite* tree, even though the set of jumps need not be finite. Enumerate only nonterminal prefixes of total clock C<a. At each valid prefix's real state Y′, charge the terminal tail starting at max(a−C,2,first legal ℓ at Y′); the tail is explicit and no unbounded list of terminal letters is required. This finite evaluation must not be confused with a finite number of breakpoints in η. Already at R=1 the only residual term is P₁((η−1)/3). Its jumps occur at

    η=1+3·2^(1−ℓ),       ℓ≥3,

and accumulate at the mantissa endpoint η=1. Each jump is positive (the newly legal crossing letter has strictly positive weight), so no cancellation removes it. Thus zero draw has finitely many jumps on bounded u-windows, but positive draw has a genuinely infinite staircase even at a one-tick suffix.


**Universal cusp at the small mantissa endpoint.** For every fixed R≥1 and either ε, the normalized profile, for η sufficiently close to 1 from above, is exactly

    Z_(ε,R)(1+) + Σ_(ℓ≥m((η−1)/3)) p_ℓ.

Here m(Y) is the least strictly legal length at start Y, and Z= P_(m+R)(y)/p_m. Indeed the j=0 term starts at (η−1)/3; as η approaches one its first legal suffix letter tends to infinity, so near one that letter already clears R. For j≥1 the base value at η=1 is (2^j−1)/3. After any finite suffix prefix its affine state has odd numerator over a power of three: each further numerator is an even multiple of the previous one minus an odd denominator. It therefore cannot hit zero at η=1. On a finite pre-crossing tree, each nonterminal decision, and each terminal threshold sufficiently near a nonzero state, is consequently constant on a small right neighborhood of η=1. This proves the cusp formula simultaneously for all finitely many j≥1. The cusp increment scales by exactly x when η−1 is divided by four. With α=−log(x)/log 4, its ratio to (η−1)^α is a **nonconstant log₄-periodic amplitude**, since the numerator has constant positive plateaux while the denominator is strictly increasing. This last claim is about a fixed residual clock, not Euclid's different R→∞ critical starting-phase amplitude.

## Three archive transfers

- [July's cube isomorphism versus flip-rank distinction](https://github.com/eliottcassidy2000/math/commit/9b24bd0945b2bfc2bf22c4856f18e13b731aaf15) prompted checking which information survives normalization. Time and initial scale can be reindexed together, but the parity/mantissa mark still controls the exact phase; ordinary tournament flip-rank is not being identified with this law.
- [March's rapidity-lattice and phase scout](https://github.com/eliottcassidy2000/math/commit/af6dc5381ca501c9ec36a503f6b2eb7da1a704bd) suggested retaining a discrete scale coordinate rather than smoothing it away. Here the exact carriers are 3-clock residue at zero draw and 2-letter parity at positive draw, not a spectral phase analogy.
- [July's strict window-threshold correction](https://github.com/eliottcassidy2000/math/commit/bb7316e907ce0a1e2c37bc26b2b7d237abfc17d5) prompted testing equality at every rational breakpoint. The replay includes the cut values themselves and uses exact positivity rather than a floating tolerance.

The methodological carryback to Pollock is to retain a small endpoint phase and verify it before taking a density limit. There is no direct transfer of these startup probabilities to prescribed tetrahedral targets.

## Exact replay (JavaScript function body)

```js
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a}
function F(a,b=1n){const g=gcd(a,b);return [a/g,b/g]}
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),mul=([a,b],[c,d])=>F(a*c,b*d);
const eq=(a,b)=>a[0]*b[1]===a[1]*b[0];
function zero(t,Y){
 if(Y[0]<=0n)return F(0n);if(t<=0)return F(1n);
 let s=F(0n);for(const l of [2,3])s=add(s,mul(F(1n,3n),zero(t-l,F((Y[0]<<BigInt(l-1))-Y[1],3n*Y[1]))));return s;
}
const ugrid=Array.from({length:101},(_,i)=>F(BigInt(i),100n)).concat([F(5n,18n),F(1n,3n),F(7n,9n),F(47n,54n)]);
let zeroChecks=0,positiveChecks=0;
for(const u of ugrid)for(let m=3;m<=9;m++)for(let r=0;r<3;r++){
 const t=3*m+r,vm=3n**BigInt(m),v4=4n**BigInt(m);
 const y=add(F(1n),mul(u,F(vm,v4)));
 const cuts=r===2?[[5,18],[47,54]]:[[5,18],[1,3],[7,9],[47,54]];
 const exp=F(BigInt((r===0?4:3)+cuts.filter(([a,b])=>u[0]*BigInt(b)>BigInt(a)*u[1]).length),3n);
 if(!eq(mul(F(vm),zero(t,y)),exp))throw Error("zero profile");zeroChecks++;
}
function first(Y){let l=2,z=Y[0]<<1n;while(z<=Y[1]){z<<=1n;l++}return l}
const X=F(1n,4n);function xpow(k){return F(1n,4n**BigInt(k))}
function tail(l){
 const e=(l-2)&1,k=(l-2)>>1;
 return mul(xpow(k),e?F(5n,12n):F(2n,3n)); // p_l=(1-x)x^floor((l−2)/2)/3 at x=1/4
}
function raw(t,Y){
 if(Y[0]<=0n)return F(0n);if(t<=0)return F(1n);
 const l0=first(Y);let sum=tail(Math.max(t,l0));
 for(let l=l0;l<t;l++)sum=add(sum,mul(mul(F(1n,4n),xpow((l-2)>>1)),raw(t-l,F((Y[0]<<BigInt(l-1))-Y[1],3n*Y[1]))));
 return sum;
}
function norm(R,eta,e){
 const K=Math.max(R,0);let s=mul(xpow((K+e)>>1),(K+e)&1?F(5n,3n):F(8n,3n));
 for(let j=0;j<K;j++)s=add(s,mul(xpow((j+e)>>1),raw(R-j,F((eta[0]<<BigInt(j))-eta[1],3n*eta[1]))));
 return s;
}
for(let m=3;m<=8;m++)for(let R=-2;R<=7;R++)for(let k=1;k<=12;k++){
 const eta=F(BigInt(12+k),12n),y=mul(eta,F(1n,1n<<BigInt(m-1)));
 const p_m=mul(F(1n,4n),xpow((m-2)>>1));
 if(first(y)!==m||!eq(raw(m+R,y),mul(p_m,norm(R,eta,m&1))))throw Error("positive profile");
 positiveChecks++;
}
return {zeroChecks,positiveChecks};
```
