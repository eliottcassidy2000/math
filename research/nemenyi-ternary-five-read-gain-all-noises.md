# Five ternary reads help at every symmetric flip rate

On the depth-two ternary tree with a fair root and independent flip probability 0<p<1/2 per edge, the [five-read policy](https://github.com/eliottcassidy2000/math/blob/f7397adc83837d3c331f101ff83775966f8cf8ec/research/weil-symmetric-broadcast-four-read-barrier-five-read-ternary.md) beats **every** fixed five-leaf bank. The best fixed shape changes at an exact threshold. The same address policy wins on both sides, so a change in the measured gain need not mean the optimal adaptive address policy changed.

Put z=(1−2p)². The excess success of the exhibited policy over the best fixed bank is exactly
```
3 z²(1−z)²/16,       0<z≤1/2,
z(1−z)²(1+z)/16,     1/2≤z<1.
```
This is a lower bound on the optimal adaptive gain everywhere (and agrees with the known optimum at p=1/3); no all-parameter adaptive optimality is asserted. The first expression equals 3p²(1−p)²(1−2p)⁴. The switch at p=(2−√2)/4 is from fixed bank (3,1,1) at low noise to (2,2,1) at higher noise; the fixed banks tie there.

## Exact computation by branch likelihood

Read one leaf in each branch. Among the majority branches choose two, called A and B. Read again in A, then read in B if the new bit agrees with A's first bit, otherwise read A's remaining leaf. Use Bayes at the end. By spin and branch symmetry the first three outcomes can be canonicalized to +++ or ++− with multiplicities 2 and 6. Choose A and B to be the first two branches in both representatives.

For a fixed bank there are only three shape orbits, (3,2,0), (3,1,1), and (2,2,1). For a root hypothesis R, compute the conditional probability by summing the branch spin s independently in each of the three branches and multiplying the three resulting likelihoods. For the fair prior, sum the larger likelihood over all terminal transcripts and divide by two. Clearing denominators, the following polynomials give success in units of 1/8192:
```
320        4096 + 7680z − 5120z² + 1536z³
311 low z  4096 + 7680z − 3584z² − 1536z³ + 1536z⁴
311 high z 4096 + 7168z − 1024z² − 3072z³ + 1024z⁴
221        4096 + 7680z − 3072z² −  512z³
policy     4096 + 7680z − 1536z² − 3584z³ + 1536z⁴
```
The two internal Bayes regimes of 311 meet at z=√5−2, where a terminal likelihood changes sign; that is distinct from the bank switch at z=1/2. Apart from a constant factor and an overall sign, the only terminal likelihood difference with a root in (0,1) is the 311 type z(2−10z+6z²+2z³)=2z(z−1)(z²+4z−1). All other types are sign-definite by the factors checked below. In particular the policy's terminal decision does not change sign inside the parameter interval.

Subtracting 221 from 320 gives −z²(1−z)/4. Subtracting 221 from the 311 low branch gives −z²(1−z)(1+3z)/16, and from the 311 high branch gives z(1−z)²(2z−1)/16. This proves the best-bank switch and the two positive gains as stated.

## Coefficient replay (no noise grid required)

A leaf label uses weights 1±(1−2p) on each edge after clearing the edge denominator 2; an unqueried leaf contributes 2. All likelihoods share normalization 2¹². The replay enumerates the likelihood differences, checks their sign factors on the two intervals, then reconstructs the coefficient table at one rational sign representative of each interval.

```js
const Z=()=>Array(13).fill(0), I=()=>[1,...Array(12).fill(0)], add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]), mul=(a,b)=>{let c=Z();for(let i=0;i<13;i++)for(let j=0;i+j<13;j++)c[i+j]+=a[i]*b[j];return c};
const M=(R,mask,v)=>{let out=I();for(let g=0;g<3;g++){let next=Z();for(let s=0;s<2;s++){let a=[1,s===R?1:-1,...Array(11).fill(0)];for(let j=g*3;j<g*3+3;j++)a=mul(a,[2*(!(mask>>j&1))+Number(!!(mask>>j&1)),mask>>j&1?((v>>j&1)===s?1:-1):0,...Array(11).fill(0)]);next=add(next,a);}out=mul(out,next);}return out;};
const ev=(a,x)=>a.reduceRight((s,b)=>s*x+b,0);
const terms=[31,79,91].map(m=>{let l=[];for(let v=m;;v=(v-1)&m){l.push([m,v,1]);if(v===0)return l;}});
const policy=[];for(const [v,w] of [[73,2],[9,6]])for(const j of [0,1]){const b=j?16:4;const v1=v|(j<<1);policy.push([75|b,v1,w],[75|b,v1|b,w]);}
terms.push(policy);
const at=(x, terms)=>{let acc=Z();for(const [m,v,k] of terms){const a=M(0,m,v),b=M(1,m,v);acc=add(acc,ev(add(a,b,-1),x)>0?a:b,k);}return acc;};
const factors = {
 "10,20,2,0": [10,20,2],
 "6,-4,-2,0": [6,2],
 "2,-4,2,0": [2],
 "10,14,6,2": [10,14,6,2],
 "6,-6,2,-2": [6,0,2],
 "2,-2,-2,2": [2,2],
 "6,2,-6,-2": [6,8,2],
 "10,12,10,0": [10,12,10],
 "2,4,-6,0": [2,6],
 "6,4,-10,0": [6,10],
};
const powers=[0,1,2,3,4,5,6,7,8,9,10,11,12];
for(const list of terms)for(const [m,v] of list){
 let a=add(M(0,m,v),M(1,m,v),-1);
 if(!a.some(Boolean))continue;
 if(a.find(y=>y)<0)a=a.map(y=>-y);
 if(powers.some(i=>i%2&&a[i])||a[0]||a.slice(9).some(Boolean))throw Error('degree');
 const b=[2,4,6,8].map(i=>a[i]/128);
 if(b.join()==="2,-10,6,2")continue;
 const g=factors[b.join()];if(!g||g.some(x=>x<0))throw Error('factor type '+b);
 let f=[...g,0,0,0,0],ok=false;
 for(let t=0;t<=3;t++){
  if(b.every((x,i)=>x===f[i])&&f.slice(4).every(x=>!x)){ok=true;break;}
  f=f.map((x,i)=>x-(f[i-1]??0));
 }
 if(!ok)throw Error('factor check');
}
const lo=terms.map(t=>at(.25,t)),hi=terms.map(t=>at(.75,t));
const expected=[
 [4096,7680,-5120,1536,0],
 [4096,7680,-3584,-1536,1536],
 [4096,7680,-3072,-512,0],
 [4096,7680,-1536,-3584,1536],
 [4096,7168,-1024,-3072,1024],
];
for(const [i,row] of [...lo,hi[1]].entries()){
 if(expected[i].some((x,j)=>x!==row[2*j])||row.some((x,j)=>x&&(j%2||j>8)))throw Error('coefficient table');
}
for(const i of [0,2,3])if(lo[i].some((x,j)=>x!==hi[i][j]))throw Error('unexpected regime');
```

The branch-count quotient separates policy topology from coefficient calibration: it is the *static* competitor, not the exhibited policy, that changes at the gain switch. This is analogous in scope, but not in mechanism, to the [Gilbreath pool-compatibility distinction](https://github.com/eliottcassidy2000/math/blob/7b1feb113290d4ac45cbfef01adb8641c3d236e0/research/ramanujan-gilbreath-cap30-minimum-pool-compatibility-and-early-feedback.md) between a static tap bank and the schedules capable of using it.

## Peak gain and the price of delaying feedback

The [full Bellman certificate](https://github.com/eliottcassidy2000/math/blob/8b96aa157339856ddbabef81c945eb89af030265/research/littlewood-ternary-broadcast-five-read-feedback-all-noises.md) proves the policy optimal throughout the interval. Combining it with the [last-read-only optimum](https://github.com/eliottcassidy2000/math/blob/d607aef0ebb321f01bd6effaadd8e84308aa9795/research/weil-ternary-five-read-noise-switch-and-last-menu.md) makes the timing price explicit. The late-only gain is z²(1−z)²/8 for z≤1/2 and z(1−z)²/16 for z≥1/2. Thus delaying feedback until the fifth read retains 2/3 of the full gain at or above the flip-rate switch, and only 1/(1+z) below it, tending to 1/2 as p tends to zero.

The absolute gains for both policies are uniquely maximized at the fixed-bank switch z=1/2. The common low-z factor z²(1−z)² increases up to 1/2. On the high-z side the derivatives of z(1−z)²(1+z) and z(1−z)² have, respectively, factors (z−1)(4z²+z−1) and (1−z)(1−3z); both are negative for 1/2≤z<1. The peak gains are **3/256** with full adaptation and **1/128** with last-step adaptation. Consequently waiting costs **1/256** in absolute success at the peak, exactly one third of the available improvement. The full peak is more than twice the [binary six-read peak](https://github.com/eliottcassidy2000/math/blob/68df008ae0c048d1a1c1729d5992de89f02c2d05/research/cauchy-broadcast-six-read-gain-all-symmetric-channels.md) 50√5/19683: equivalently 59049>25600√5 (square both positive sides). These are finite relative improvements over fixed banks, not absolute reconstruction rates for growing depth.
