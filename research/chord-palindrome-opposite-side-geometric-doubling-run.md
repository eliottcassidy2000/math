# The opposite side of a large chord gap has a geometric doubling run

Use the balanced palindrome score and pivot `P 0 1^a 0^b → P 1 0^(b+1) 1^(a−1)`. Put L=max(a−1,b), S=min(a−1,b). The [descending shadow](https://github.com/eliottcassidy2000/math/blob/3e967674246b68c9ec2c6745ff0b1fc8544187fd/research/chord-palindrome-macroscopic-geometric-carry-shadow.md) is on the left when b>a−1 and on the right when a−1>b. Walk instead on the opposite side.

For fixed moment order q>1 sample a gap with weight proportional to its qth power and set x=2^q. The number K of consecutive upward steps has limiting law **Pr(K≥k)=x^(−k)**, k≥0. On each fixed finite K event, those steps have successive ratios 2+o(1) in probability, and the next ratio is o(1). More precisely the fixed finite initial ratio pattern converges in law to K copies of 2 followed by 0, stopping at that first small ratio. At q=2 the first opposite/main ratio tends to 2 with probability 1/4 and to 0 with probability 3/4. Four consecutive doubles have limiting probability 1/256. On the descending side the first ratio tends to 1/2 regardless of K.

## Exact pivot moves

By the [affine carry slope](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md), the gap is K_ab·z+O(K_ab), z the integer obtained by stripping the leading one of P. The leading part of K_ab is 2^(a+2)·4^b for long zeros and 2^(b+3)·4^(a−1) for long ones, provided the short run is fixed as the long run grows.

- **Long zeros, walk right.** If a>1, the next pivot uses the final ones of the right endpoint, has type (a−1,0), and extends P by b+1 digits. The gap ratio tends to zero. If a=1 and P=R0 1^r, the right endpoint is R0 1^(r+1) 0^(b+1). The next pivot has type (r+1,b+1) with prefix R. The relative leading coefficient is asymptotic to 2^(r+2), while z_R/z tends to 2^(-(r+1)), giving ratio 2. If r=0, chop the last zero of P and repeat. If r>0, it is the last double: the new a is bigger than one. Therefore for a=1 the number of doubles is one plus the number of terminal zeros of P.
- **Long ones, walk left.** If b>0, the preceding pivot has type (1,b−1), extending P by a digits, and has negligible relative gap. Otherwise write P=R1 0^r. The preceding pivot has type (a+1,r) and prefix R, giving the same coefficient and truncation ratios. Therefore for b=0 the number of doubles is one plus the terminal ones of P.

These fixed-run estimates take the long run and the stripped prefix value to infinity, with the other named runs bounded and the shortened prefix still valid. The limiting calculation below handles lexical endpoints.

## The length law

The [supercritical moment reweighting](https://github.com/eliottcassidy2000/math/blob/bf5a25aae6c1d7d855510e7afea97f4a33d4706c/research/cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md) gives the limiting short-run probabilities x^(-1)(1−1/x)^s, s≥0, conditional on either long-run direction. Thus S=0, necessary for even one double, has limiting probability 1/x.

In the long-zero direction the prefix ones density tends to 1−1/x; in the long-one direction the prefix ones density tends to 1/x. In either case the terminal symbol that extends the upward run has probability 1/x. To see this for the last k−1 digits *under the moment tilt*, approximate the fractional-prefix weight Z^q by a function of its first J bits. Joint finite samples of disjoint initial and terminal bits are asymptotically independent by sampling without replacement at convergent composition. Then let J grow, using the uniform error in truncating the fraction Z. The tilted terminal runs are tight by this argument for both terminal symbols, and the stripped prefix after a tight truncation diverges, since both prefix bit counts grow. Thus the fixed-run estimates apply in probability on each finite K event and the tail Pr(K≥k) tends to x^(−k) on both sides.

This is an ordered chord-code statistic, not a statement about Chan–Pak coverage or the Gauss circle error.

## Exact integer examples

Each example has balanced half-word length 200. The first four upward steps agree with doubling within 10^−12 in relative ratio, then the fifth ratio is less than 10^−12. The replay tests the tolerances with integers.

```js
function H(s){let h=0n,x=0n,p=0n;for(const c of s+[...s].reverse().join('')){let a=BigInt(c);if(!a)h+=x+p;x=2n*x+a;p=a;}return h;}
function next(w){const t=/01+0*$/.exec(w);if(!t||t.index===0)return;const u=t[0],a=u.split('1').length-1,b=u.length-a-1;return w.slice(0,t.index)+'1'+'0'.repeat(b+1)+'1'.repeat(a-1);}
function prev(w){const t=/10+1*$/.exec(w);if(!t||t.index===0)return;const u=t[0],b=u.split('0').length-2,a=u.length-b-1;return w.slice(0,t.index)+'0'+'1'.repeat(a)+'0'.repeat(b);}
function run(P,a,b,side,n){
 let v=P+'0'+'1'.repeat(a)+'0'.repeat(b),w=next(v),g=H(v)-H(w),r=[];
 if(2*v.split('1').slice(1).length!==v.length)throw Error("not balanced");
 for(let i=0;i<n;i++){
  let gg;if(side==="right"){let y=next(w);gg=H(w)-H(y);w=y;}else{let y=prev(v);gg=H(y)-H(v);v=y;}
  r.push([gg,g]);g=gg;
 }return r;
}
const checks=[
 run('10'.repeat(35)+'1'.repeat(63)+'01'+'000',1,60,'right',5),
 run('10'.repeat(35)+'0'.repeat(63)+'10'+'111',61,0,'left',5)
];
for(const row of checks)for(let i=0;i<row.length;i++){
 const [g,h]=row[i],error=i<4?g-2n*h:g;
 if((error<0n?-error:error)*1000000000000n>h)throw Error("step "+i);
}
```
