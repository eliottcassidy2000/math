# Width eight: four moments fail with strict signs, and the admissible width-seven seed pads without dilation

This fills the width-eight gap between [the width-six/seven Pascal result](https://github.com/eliottcassidy2000/math/blob/8698d314bd1aff2df7719d003601b94ed2ddfaf8/research/gilbreath-ideal-moment-aliases-pascal-padding.md) and [Euler's width-nine degree-five seed](https://github.com/eliottcassidy2000/math/blob/39b74fbdac98d551cf1b119168313eab807c2ad1/research/gilbreath-width-nine-five-moment-pascal-obstruction.md). The examples remain templates, not consecutive-prime realizations.

## Two strict width-eight tapes with the same first four moments

Use the following cumulative half-offsets:
```
0,1,581,625,2209,3141,3405,9405,11905
0,1,501,721,2165,3265,3309,9405,11905.
```
The five free sites come from the non-reflected degree-four family (2.15) in [Choudhry's 2003 paper](https://www.e-periodica.ch/cntmng?pid=ens-001%3A2003%3A49%3A%3A77#page=4) at parameter -1/11: clear denominators by multiplying by 11³ and translate by 2065. Thus four moments match; the short code below also checks the identities directly. The shared full sign tape is `+-+--+--+-++-+--+--++--+-+--`, with no ties. The apices are 1871 and 1815. Five moments suffice at width eight by Newton identities. Dilation gives any prescribed shared finite wheel bank and dyadic precision, and joint all-prime admissibility, as in the earlier result.

**Why the reflected degree-four family cannot do this, even if ties are allowed.** Center the five free sites to sum zero. For a reflected pair, the four internal gaps are reversed. Their three signs of adjacent difference reverse and negate, so equality forces the central sign to be zero. Writing the middle three sites as t−a,t,t+a, the outer two then have center −3t/2 and positive radii b, with b>a+(5/2)|t| from the ordering. Equality of the third moment with its own negative means its centered third moment is zero. The moment is t(6a²−9b²−15t²/4), forcing t=0. The five sites are then themselves symmetric, not a distinct pair. This obstruction uses only signs on the four internal gaps, hence no choice of pinned outside sites repairs it. The non-reflected family above supplies the missing geometry.

## Pad Hadamard's span-150 seed without touching any of its old sites

Take [Hadamard's minimum admissible seed](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md):
```
0,1,25,36,124,142,145,150
0,1,22,40,121,144,145,150.
```
The original union has 12 sites and at p=3,5,7,11 its occupied counts are 2,4,6,6 respectively. For any desired number t of common appended sites, choose each new site to be a multiple of all odd primes up through 12+t. Each is then 0 at every potentially troublesome small wheel, as was the already present origin. Larger primes cannot be exhausted by 12+t sites. Prime offsets are doubled, so the prime 2 remains harmless. Choose each new site sufficiently far right in that progression that its new half-gap dominates the old right-edge sums. The strict comparisons and first three moments therefore still match, with *no dilation of the old seed at all*. Marginal histograms mod 3,5,7 continue to match and the joint mod-15 histogram continues to differ because equal increments cannot change equality or inequality.

The absolute apex discrepancy is the absolute value of P(t), where the signed discrepancy is (-1)^tP(t) and the forward differences of P at zero are (2,2,18,-3,-13,-2). Its values for t=0,...,6 are (2,4,24,59,93,95,17). For t>=7, in the Newton expansion the -13 binom(t,4) term dominates 18 binom(t,2), while -3 binom(t,3) dominates the constant plus linear 2+2t. Therefore P(t)<0 there, with no exceptional nonnegative integer. This gives strict, jointly admissible aliases at **every width at least seven**, keeping the original coordinates and their mod-15 distinction.

There is also a zero-free padding route from [Gauss's span-113 strict seed](https://github.com/eliottcassidy2000/math/blob/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767/research/gilbreath-width-seven-strict-span-113.md), after admissibility dilation. Its reversed right-edge difference is (4,-6,-1,1,3,1,0). Its rising-binomial P(t) is positive for all integers t>=0: the cubic covers the negative quadratic for t>=1, and the quartic covers the negative linear term at t>=2; P(0)=4,P(1)=2. The undilated Gauss seed itself does not pass all wheels.

## Short direct replay

```js
const seeds=[
 [[0,1,581,625,2209,3141,3405,9405,11905],[0,1,501,721,2165,3265,3309,9405,11905],4,[1871,1815]],
 [[0,1,25,36,124,142,145,150],[0,1,22,40,121,144,145,150],3,[3,1]],
 [[0,14,52,55,78,86,101,113],[0,14,50,58,76,87,101,113],3,[5,1]]
];
function r(S){let h=S.slice(1).map((x,i)=>x-S[i]),E=[],s="";while(h.length){E.push(h.at(-1));h=h.slice(1).map((x,i)=>{let d=x-h[i];s+=d<0?"-":d>0?"+":"0";return Math.abs(d)})}return {s,E};}
const C=(x,j)=>{let z=1;for(let i=1;i<=j;i++)z=z*(x-i+1)/i;return z};
for(const [A,B,n,apex] of seeds){let x=r(A),y=r(B);
 if(x.s!==y.s||x.s.includes("0")||String([x.E.at(-1),y.E.at(-1)])!==String(apex))throw Error("sign or apex");
 for(let j=1;j<=n;j++){const f=X=>X.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);if(f(A)!==f(B))throw Error("moment");}
 if(n===3){const d=x.E.map((z,i)=>z-y.E[i]).reverse();
 for(let t=0;t<=30;t++)if(d.reduce((s,v,j)=>s+v*C(t+j-1,j),0)===0)throw Error("padding");}
}
const [a,b]=seeds[1];
for(const [p,n] of [[3,2],[5,4],[7,6],[11,6]])if(new Set([...a,...b].map(x=>x%p)).size!==n)throw Error("wheel");
```

## Independent archive lenses

- [The quintic's marked dyadic image](https://github.com/eliottcassidy2000/math/commit/265b3af0eab95647074f2fa4ac4803e7bb6fccb6) isolates the even branch after the odd branch already saturates the coarse image. Here the reflected and non-reflected moment families similarly have different behavior under the named interior signs, despite identical scalar output moments.
- [Odd CRT holonomy on three Pell clocks](https://github.com/eliottcassidy2000/math/commit/7cfab1b6162a730e9478d4528792a3a1444fcedc) proves that every pair of square reports can match while no three-way exponent does. Here separate histograms agree at 3 and 5 while the combined address at 15 does not. The padding preserves that difference exactly.
- [Singer-flag fault budgets](https://github.com/eliottcassidy2000/math/commit/243ef61df84dc7f4a09d47983a9f4bfe8e06020a) preserve a target under the addition or loss of named flags by a cut certificate. Here the right-edge dominance gives the exact sign constraint for each added site, and CRT guarantees the finite wheel constraints are unchanged.
