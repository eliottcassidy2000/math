# The fair-input Rule 30 zero-run forecast has a 32-ray support

**Exact scope.** In the fair characteristic model of [Shannon](https://github.com/eliottcassidy2000/math/commit/dc0e2b01904771095b857b2247d4b089df07f6f2) and [Euler](https://github.com/eliottcassidy2000/abstract-structures/commit/8a16c3acae323714b299d05bc761f9740f2e97ad), condition on n consecutive no-flips. For k≤26,604 and n≥16(2k−1), the conditional law of the next k flips has entropy less than six bits. For 210≤k≤26,604 its support has exactly 32k−3376 words, so at k=26,604 there are 847,952 possible words, out of 2^26604. The support does not depend on the phase of n, though the weights generally do. This is a fair-input speed-one observation, not the single-seed center.

## Quotient by the first nonzero coordinate, then by the prediction phase

Shannon's exact trimming leaves a fair iid suffix z, acted on n times by G:
```
(Gz)_j = z_(j-2) XOR (z_(j-1) OR z_j),  z_(-2)=z_(-1)=0.
```
On a finite prefix this is precisely the left-diagonal Rule 30 recurrence (with the two zero columns). The classical reset/doubling/fork rule is [Rowland §5](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf#page=17); see also [Cappallo, Lemma 1](https://hexagonmath.org/pdf/2612.00525v2#page=3). Suppose the two previous periodic columns over the current prefix period P are a,b. The next bit evolves by x_(t+1)=a_t XOR (b_t OR x_t). If b ever hits 1, the next column's phase is forced by the last such hit and still repeats with period P. If b is zero, the accumulated XOR of a over P either doubles the period or permits two inequivalent extensions. Doubling still gives a single orbit over the old orbit: the two choices are translates by P, not new orbits.

The leading zeros and the first 1 never change under G. Starting at that 1, there is only one recurrent orbit on each fixed prefix through width 53,208 (the first fork is at width 53,209); its periods through that width are 1,2,4,8,16, appearing at widths 1,4,9,30,401. These are classical stripe records, not new order thresholds. The short replay below constructs the periodic columns and independently supplies the exact finite certificate needed here. Once the old prefix has settled, the next coordinate settles within P ticks if it has a reset, and is already on its doubled orbit at that time if there is no reset. Thus the full m-bit prefix settles within 16(m−1) in this range, uniformly over z.

For any finite m, once the image has settled onto its recurrent set, every recurrent state has positive mass: take its n-step periodic predecessor as the initial m-bit prefix, an event of positive fair probability. This is why support can be calculated without enumerating 2^m weights. With m=2k, the number J of leading zero bits before the first 1, censored at m, has entropy 2(1−2^(−m)). Given J, the prefix is now one of at most 16 phases of a single orbit (or just zero if censored). Its deterministic projection to the flip forecast has entropy strictly less than 2+4 bits.

## Exact count from two episode prefixes, without enumerating forecast words

If J=2a+r, r=0 or 1, the first a flips are zero. Deleting those a ticks and 2a input positions advances the active suffix by G^a. The following flip is 1, since its first two bits include the first nonzero bit. For h=k−a, let W_h be the number of distinct h-flip forecasts that begin with 1 from the two recurrent prefixes with their first 1 at position 0 or 1, taking every available orbit phase. Different values of a have different first-one positions, so the exact support is 1+sum_(h=1)^k W_h. The all-zero word supplies the 1. The sets W_h are consistent under truncation, so their sizes are nondecreasing. Always W_h≤2·16=32 in the fork-free range. The replay finds W_210=32 and 1+sum_(h=1)^210 W_h=3344, hence the stated affine formula for the entire range. For k=15 the count is 94; some individual forecasts identify a full eight-phase *state* on its recurrent branch. Support alone does not prove that the fair weights distinguish all those phases.

**Transfer to the prime work.** The [cap-two absolute-difference result](https://github.com/eliottcassidy2000/math/commit/0202b70fe54ec72a7baeaccf8214ff89f188d508) explicitly gives unbounded probability phases and no finite hidden-state model even when the complete parity trace is iid fair. Here the different, nonlinear geometry gives a sparse forecast support after a geometric run, and exact weights still require the live phase. Neither model's probability law substitutes for the next marked driver on actual primes.

```js
function wall(end){
 let a=[0],b=[1], clocks=[[1,1]],fork;
 for(let j=1;j<end;j++){
   const p=a.length,live=b.some(Boolean);
   let x=0;
   if(live)for(let t=0;t<p;t++) x=a[t]^(b[t]|x);
   const c=[];
   for(let t=0;t<p;t++){c.push(x);x=a[t]^(b[t]|x);}
   if(x!==c[0]){a=b.concat(b);b=c.concat(c.map(i=>i^1));clocks.push([j+1,b.length]);}
   else if(!live){fork=j+1;return {clocks,fork};}
   else{a=b;b=c;}
 }
 return {clocks,fork};
}
function words(k){
 const w=BigInt(2*k),mask=(1n<<w)-1n;
 const G=x=>((x<<2n)^((x<<1n)|x))&mask;
 const F=(x,l)=>{let s="";for(let i=0;i<l;i++){s+=((x&3n)!==0n?"1":"0");x^=(x>>1n)|(x>>2n);}return s;};
 let x=1n;for(let j=0;j<32*k;j++)x=G(x);
 let head=[x];for(x=G(x);x!==head[0];x=G(x))head.push(x);
 let out=new Set(["0".repeat(k)]);
 for(let n=0;n<k;n++)for(let x of head)for(let b of [0n,1n])out.add("0".repeat(n)+F((x<<b)&mask,k-n));
 return [out.size,head.length];
}
const w=wall(53209), a=words(209), b=words(210);
if(JSON.stringify(w)!=='{"clocks":[[1,1],[4,2],[9,4],[30,8],[401,16]],"fork":53209}')throw Error("wall");
if(a[0]!==3312||b[0]!==3344||words(15)[0]!==94)throw Error("episode");
```
