# Exact dyadic dilation in the Gilbreath sparse-overlap graph

The [width-94, 124-step witness](https://github.com/eliottcassidy2000/math/blob/436cde042b0175471e8f9784b5e4696901a83af2/research/euler-gilbreath-width94-124-step-transient.md) is not tied to one width. A dyadic enlargement preserves all sparse-overlap constraints, scales the first hitting time exactly, and doubles periods rather than merely extending an existing cycle to more spatial slots.

Write v_i(t)=∇^(i+1)c_t for 0≤i<H, where ∇=1+backward shift over F₂ and c is the raw comparison word. The Pascal overlap is v_i(t)=v_i(t+1)+v_(i+1)(t+1) for i<H−1. Conversely any path satisfying this overlap is realized by such c, by choosing c_0, solving backward triangularly for c_(−1),…,c_(−H) from the initial state, and taking c_(t+1)=c_t+v_0(t+1) going forward. So this applies to every finite overlap witness, not just a specially constructed word.

For a=2^k, repeat each raw bit a times: c'_(at+h)=c_t for 0≤h<a. At enlarged width aH write derivative orders as aj+r, 0≤r<a. Using ∇^a=1+backward shift by a, order aj is exactly the old order j. For 1≤r<a, the order aj+r value is
```
binom(r−1,h) · ∇^(j+1)c_t mod 2.
```
Indeed the r-fold low operator has even total coefficient, and a term at displacement u changes to the previous old cell exactly when u>h. Its coefficient sum is Σ_(u>h) binom(r,u) mod 2 = binom(r−1,h) mod 2. Thus each old derivative j≥1 supplies one direct copy and one copy for every r∈[1,a−1] with h a binary submask of r−1. The copy count is exactly 2^(k−popcount(h)): count the supersets of h in [0,a−1], exclude the all-ones address, then restore the direct copy.

Consequently the exact weight at time at+h is 2^(k−popcount(h)) times the old weight at t. Projecting the order-a,2a,…,aH derivatives recovers the old state in every phase. In particular:

- A path of cap s lifts to cap as, preserving strict half if H>2s. A first zero at time N becomes a first zero at aN, not merely an upper bound. Uniqueness of the sparse successor in both graphs comes from the two possible successors being complements. Thus the width-94 example gives 248 steps at width 188, 992 at 752, 1,984 at 1504, and 124·2^k at width 94·2^k for every k. These are lower bounds, not global maxima.
- A nonzero least-period P cycle lifts to a least-period aP cycle. Any period of the lifted orbit must be divisible by a: its maximum weight is positive and occurs only at phase h=0 (only there is the copy count a). Projection at phase zero then forces the quotient period to be divisible by P. Period aP is immediate from the replicated state formula. In particular the [period-21 cap-ten clock](https://github.com/eliottcassidy2000/math/blob/49eb839968cb523a0a9aea76f10e49cfb79531bc/research/shannon-gilbreath-sparse-overlap-uniform-width-and-two-21-cycles.md) produces a genuine period-42 orbit at width 42 and cap 20, distinct from the period-21 clock's [ordinary spatial width re-entry](https://github.com/eliottcassidy2000/math/blob/26a206a25348efdd1ddb3fbdc3ad2a518e82a831/research/lagrange-gilbreath-trace-clock-tap-law-and-width-reentry.md) at the same width and cap.

The two ways to make a wider board therefore do not commute: adding spatial taps can preserve the old period, but repeating raw time samples produces a new period with a marked dyadic clock. This is a Pascal/Rule-90 statement for formal parity tapes, not a prime-realization claim.

## Independent difference replay for the 170-step witness

The newer [width-94, 170-step witness](https://github.com/eliottcassidy2000/math/blob/5056ccf5787326bee704a44902e09bc070267af9/research/cauchy-gilbreath-width93-and94-170-step-sparse-transient.md) immediately raises the bound to 170·2^k at width 94·2^k. The replay checked 340 steps at width 188, 1,360 at 752, and 2,720 at 1504.

```js
const H=94,rev="11001100110011000000000000110011001101110100000001000010000101011001001110000010010010100100100001100000011000000000000000000000000000000000000000000000000000000111111100";
let x=0n;const S=[x],top=1n<<93n;
for(const b of rev){x=((x^(x>>1n))&(top-1n))|(b==="1"?top:0n);S.push(x);}
S.reverse();const N=S.length-1,pc=x=>{let w=0;while(x){x&=x-1n;w++;}return w;};
const raw=new Uint8Array(H+N+2);const at=i=>raw[i+H];
for(let i=1;i<=H;i++){let b=Number((S[0]>>BigInt(i-1))&1n);for(let k=0;k<i;k++)if((i&k)===k)b^=at(-k);raw[H-i]=b;}
for(let t=1;t<=N+1;t++)raw[H+t]=at(t-1)^Number((S[t]??0n)&1n);
const stats=[];
for(const a of [1,2,4,8,16]){
 const A=Uint8Array.from({length:raw.length*a},(_,t)=>raw[Math.floor(t/a)]),w=new Uint16Array(a*N+1);
 for(let d=1;d<=a*H;d++)for(let i=A.length-1;i>=d;i--){A[i]^=A[i-1];const t=i-H*a;if(t>=0&&t<=N*a)w[t]+=A[i];}
 if(w[N*a]!==0)throw Error("final");
 let max=0;for(let k=0;k<N*a;k++){const rhs=2**(Math.log2(a)-pc(BigInt(k%a)))*pc(S[Math.floor(k/a)]);if(w[k]!==rhs||rhs===0)throw Error([a,k,w[k],rhs]);max=Math.max(max,rhs);}
 stats.push([a,a*H,a*N,max]);
}console.log(stats);
```


## Trim the first a−1 taps without losing any time

Keep **orders a,…,aH**, a contiguous window of width a(H−1)+1. This deletes only the non-direct copies of the first old derivative. Projection at the multiples of a still recovers the entire old state at every phase. With m=2^(k−popcount(h)), the exact weight becomes
```
m·weight(v(t)) − (m−1)·v_0(t).
```
Thus the cap is still as, and a(H−1)+1>2as. The first zero still occurs at exactly aN. Applying this to the upper width-93 projection of [Weil's 202-step witness](https://github.com/eliottcassidy2000/math/blob/0616b7ae94e5d9ce8bfe76f0cdfe5b7ae355de7f/research/weil-gilbreath-width93-94-202-and-dyadic-transient-lift.md) yields **202a steps at width 92a+1, cap 46a**, improving the reverse spacings' 201a+1 steps at the same parameters. The difference is that repeating the raw time tape keeps the first nonzero old state visible at every subphase. Independent replay verified 404 steps at width 185, 1,616 at 737, and **3,232 at width 1,473**.

A cycle of maximum old weight W≥2 still has exact least period aP after trimming. At phase zero its maximum is at least a(W−1)+1, strictly above aW/2, the bound in every other phase. The same phase marker and projection establish the period. In particular period **42 already occurs at width 41 and cap 20**, alongside the spatially extended period-21 clock at the exact same parameters.

```js
const H=93,rev="1111111111111100111100111111110011110011100000110001100101110101001101000111010011110010100000100010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000";
let x=0n;const S=[x],top=1n<<93n;
for(const b of rev){x=((x^(x>>1n))&(top-1n))|(b==="1"?top:0n);S.push(x>>1n);}
S.reverse();const N=S.length-1,pc=x=>{let w=0;while(x){x&=x-1n;w++;}return w;};
const raw=new Uint8Array(H+N+2);const at=i=>raw[i+H];
for(let i=1;i<=H;i++){let b=Number((S[0]>>BigInt(i-1))&1n);for(let k=0;k<i;k++)if((i&k)===k)b^=at(-k);raw[H-i]=b;}
for(let t=1;t<=N+1;t++)raw[H+t]=at(t-1)^Number((S[t]??0n)&1n);
const stats=[];
for(const a of [1,2,4,8,16]){
 const A=Uint8Array.from({length:raw.length*a},(_,t)=>raw[Math.floor(t/a)]),w=new Uint16Array(a*N+1);
 for(let d=1;d<=a*H;d++)for(let i=A.length-1;i>=d;i--){A[i]^=A[i-1];const t=i-H*a;if(d>=a&&t>=0&&t<=N*a)w[t]+=A[i];}
 if(w[N*a]!==0)throw Error("final");
 let max=0;for(let k=0;k<N*a;k++){const m=2**(Math.log2(a)-pc(BigInt(k%a))), old=S[Math.floor(k/a)]; const rhs=m*pc(old)-(m-1)*Number(old&1n);if(w[k]!==rhs||rhs===0)throw Error([a,k,w[k],rhs]);max=Math.max(max,rhs);}
 stats.push([a,a*(H-1)+1,a*N,max]);
}console.log(stats);
```
