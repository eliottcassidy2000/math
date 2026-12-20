# The four-prime parabola has two forbidden progressions, not three

The [quadratic-exponent four-prime host](https://github.com/eliottcassidy2000/math/commit/3a95157ac37c4a78e3d45989367a7eed0434bbac) leaves three symmetric candidate shapes after the formal linear and quadratic reads. The real sign conditions eliminate one of these for **every** admissible prime modulus. The other two give a tight extremal equivalence for the chart, strengthening the [one-pattern density barrier](https://github.com/eliottcassidy2000/math/commit/d84fcbe9022fd7d0cc207844a89642ad9921b085).

Let \(q\equiv7\bmod120\) be prime, \(t\in[0,q/16)\cap\mathbb Z\), \(R(t)=[t^2]_q\), and \(X(t)=32qt+R(t)\). For four selected parameters, form the usual triangular board of three consecutive gaps and their three iterated absolute differences (scaling by a common positive factor does not matter). A zero or equality occurs **if and only if** one of these two cases holds:
1. Parameter gaps are \(d,d,d\) and \(R_0-3R_1+3R_2-R_3=0\) over the integers.
2. Parameter gaps are \(d,2d,d\) and \(R_0-2R_1+2R_2-R_3=0\) over the integers.

## Why the three formal survivors become two actual ones

Use Hadamard’s full stencil table, with the same bounds for lifting its cleared ratios. Support at most three is excluded by the Vandermonde moment read. In full support the only normalized parameter positions left are symmetric \((0,r,1-r,1)\) at \(r=1/4,1/3,3/8\). In the first two cases the respective stencil rows are uniquely \((1,-2,2,-1)\) and \((1,-3,3,-1)\), up to sign. Let \(a,b,c\) be the actual \(X\)-gaps and \(u=|b-a|,\ v=|c-b|,\ w=|v-u|\).

* For \(r=1/4\), the integer stencil says \(b=a+c\). It necessarily gives \(u=c,\ v=a\), so is a genuine collision.
* For \(r=1/3\), the stencil says \(2b=a+c\). It necessarily gives \(u=v\), so is a genuine collision.
* For \(r=3/8\), write the parameter gaps as \(3d,2d,3d\), \(d\ge1\). The actual gaps \(a,c\) lie within \(q\) of \(96qd\), while \(b\) lies within \(q\) of \(64qd\). Thus \(u=a-b\) and \(v=c-b\) both lie within \(2q\) of \(32qd\), and \(w=|a-c|<2q\). These four magnitude bands are strictly disjoint and the only possible failures are \(a=c,\ u=v,\ w=0\), all equivalent. But \(a=c\) has stencil \((1,-1,-1,1)\); comparing the linear and quadratic reads would require one of the degenerate ratios 0 and 1, already excluded. Hence this candidate is never bad even if its own formal row vanishes.

The high-digit contributions vanish on the two actual patterns, so their exact stencil equalities are precisely the residue equalities stated above.

## The chart’s extremal function, with a quantitative width barrier

For an integer interval \(I\) in the parameter chart, let \(H(I)\) be the largest size of a good parameter set, and let \(E(N)\) be the largest subset of an interval of \(N\) integers avoiding **both** dilates of \(\{0,1,2,3\}\) and \(\{0,1,3,4\}\). Then
\[
 E(|I|)\le H(I)\le 4E(|I|).
\]
The lower bound uses the exact classification. For the upper bound color each residue \(R(t)\) by which quarter of \([0,q)\) contains it. On either pattern the residue stencil is zero mod \(q\); within one color the absolute stencil sum is less than \(q\), since its positive weight is at most four and the bin width is \(q/4\). It is therefore zero over the integers, contradicting goodness. Every color class avoids both patterns. The same statement would hold if all residue values were first translated by the same offset modulo \(q\).

As a corollary, the [Green–Tao polylogarithmic \(r_4\) bound](https://arxiv.org/abs/1705.01703) implies that any good chart subset of size \(K\) has parameter diameter \(D\gg K(\log K)^c\) for some absolute \(c>0\). This follows from \(K\le4r_4(D+1)\) and \(D+1\ge K\). The modulus is at least \(16D\), and the actual diameter is at least \(32qD-q\), so any such chart has width \(\gg K^2(\log K)^{2c}\), **even before** filtering for primes. This does not rule out logarithm-free quadratic width in a different construction. It also does not settle five selected primes or the leading Gilbreath wall.

The [marked K4 overlap principle](https://github.com/eliottcassidy2000/abstract-structures/blob/3892ebc2c31225c518c810a7a833eae3430d3763/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md) motivates reading the actual sign chamber rather than the formal polynomial. The [wired tensor cut comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) makes the quarter-residue guard a named no-carry read, and the [Paley projective carry calculation](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) likewise separates a modular identity from its integer lift.

## Exact finite replay

```js
function test(q){
const N=Math.ceil(q/16),R=Array.from({length:N},(_,t)=>t*t%q),X=R.map((r,t)=>32*q*t+r);
let hits=[0,0],carry=[0,0], harmless=0;
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)for(let l=k+1;l<N;l++){
 const d1=j-i,d2=k-j,d3=l-k;
 const type=d1===d3?(d1===d2?0:2*d1===d2?1:3*d2===2*d1?2:-1):-1;
 const a=X[j]-X[i],b=X[k]-X[j],c=X[l]-X[k],u=Math.abs(b-a),v=Math.abs(c-b),w=Math.abs(v-u);
 const D=[a,b,c,u,v,w],bad=D.some(t=>t<=0)||new Set(D).size<6;
 const E=type===0?R[i]-3*R[j]+3*R[k]-R[l]:type===1?R[i]-2*R[j]+2*R[k]-R[l]:1;
 if(bad!==((type===0||type===1)&&E===0))throw Error([q,i,j,k,l,D,type,E]);
 if(type===0||type===1){hits[type]++;if(E!==0)carry[type]++;}
 if(type===2)harmless++;
}
return {q,hits,carry,harmless};
}
console.log([127,487,607,727].map(test));
```
