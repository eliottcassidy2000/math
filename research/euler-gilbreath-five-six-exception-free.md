# The five- and six-lane onsets are also exception-free

Extend [the explicit seven-lane threshold](https://github.com/eliottcassidy2000/math/blob/411b2260abefb2ebc5c0f731f518e6d7048dc706/research/gilbreath-deficit-explicit-exception-free-counts.md). For m=5,6 and (m−1)s≤D≤ms, with s=z* and at least m available lanes, only the equal (m−1)- and m-lane configurations can optimize. The proof improves the trial by biasing its rounding split and then spends the tangent-loss budget on two lanes, rather than on the exceptional lane alone.

Use g(z)=Mz−Δ(z), with .788<s<.789 and .75<M<.751. The upper bound on M follows because Δ(.789)<.59226, q(.789)>.75 and q decreases from s to .789. Hence Ms=Δ(s)<.59226−.75(.789−s), giving M<.751. For u=D/s−(m−1)≤.43, the equal (m−1)-lane trial costs at most (m−1)g(.789(1+.43/(m−1))). For u≥.43, the equal m-lane trial costs at most m g(.788(1−.57/m)). These use g increasing above its zero s and decreasing toward s from the left in the relevant concave branch. All four upper bounds are below .031, by the integer checks below. Hence any optimum has total loss below .031.

As in the cited seven-lane proof, g>.0313 on [.05,c], so an exceptional lane must be smaller than .05. If a large lane has y≥.921, each such lane costs at least g(.921)>.017. An optimum with exactly m active lanes and one exception has m−1 equal large lanes, so that would already cost more than .031. Thus y<.921. The cited marginal bounds now give q(x)<.235 and q(y)>.43, excluding the exception by transfer. Optimizers using at most m−1 lanes reduce to the equal (m−1)-lane bank by [the lower-count comparison](https://github.com/eliottcassidy2000/math/blob/87e531d1f25114fe3afabce7c1d21748825e41b9/research/euler-gilbreath-m-lane-no-reversal.md); it is feasible since ms<m−1. The tangent cap rules out more than m lanes. This proves the two-candidate law.

## Integer replay

Use isqrt, logI and scale S from [the unit-deficit certificate](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md). Append this code. One last comparison, q(.789)>.75, follows by using the lower log bound in the exact formula q=2b(artanh(u)/u−1/(1+u²)); an explicit integer check is included.

```js
function deltaI(n,d){
 const b=d-n, D=d*d, B=b*b;
 const u=isqrt((D-B)*S*S/D);
 const [l,h]=logI(B,2n*D-B);
 return [l+u*logI(S+u,S-u)[0]/S,h+((u+1n)*logI(S+u+1n,S-u-1n)[1]+S-1n)/S];
}
const cases=[[8738175n,10000000n,4n],[698168n,1000000n,5n],[856854n,1000000n,5n],[71314n,100000n,6n]];
for(const [n,d,k] of cases){const U=(751000n*S*n/(1000000n*d)+1n-deltaI(n,d)[0])*k;if(U>=31n*S/1000n)throw Error(String(U));}
const lower=75n*S*921n/100000n-deltaI(921n,1000n)[1];
if(lower<=17n*S/1000n)throw Error(String(lower));
if(deltaI(789n,1000n)[1]>=59226n*S/100000n)throw Error("M upper");
const bv=211n, den=1000n, tt=den*den-bv*bv;
const rootLo=isqrt(tt*S*S/(den*den));
const logLow=logI(S+rootLo,S-rootLo)[0];
const aLow=logLow*S/(2n*(rootLo+1n));
const qLow=2n*bv*(aLow-(den*den*S/(den*den+tt)+1n))/den;
if(qLow<=75n*S/100n)throw Error("q lower");
```

This is a Gaussian coefficient optimization. It leaves the three- and four-lane phases outside this proof.
