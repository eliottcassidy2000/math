# A 26-bit Lucas certificate for odd first failures losing three units

**Result.** An odd first wall failure of height h cannot have raw origin G=h+3 when G−1 has any prime divisor q≤67,108,866. This is an all-depth result on the actual consecutive-prime wall, with a finite, independently replayable certificate. It does not exclude even failures or later failures after an earlier bad cell.

Two improvements combine: [Riemann's Bertrand exclusion](https://github.com/eliottcassidy2000/math/commit/fe09d92936329af061705d9665e653515912ac0a) cuts the period requirement roughly in half; a segmented sieve extends [Hardy's forbidden-Lucas pair](https://github.com/eliottcassidy2000/math/commit/2532f54ff6da2f902636be366449bfe7b8e18127) and [Parmenides's largest-shift test](https://github.com/eliottcassidy2000/abstract-structures/blob/8410eda12489c793d92ada70be8b480516d6ff90/abstract-concepts/gilbreath-three-unit-odd-failure-two-universal-lucas-witnesses.md) to L=2^26.

## Remove the prime q from the bridge

By Euler's first-failure collar, the rightmost height h+1 at last black depth s pays one final unit. If the first toll is 2, Hardy already excludes the route independently of q. Otherwise it pays 1 first, stays at G−1, then pays 1 into h+1. Before the second toll let r be the row of the G−1 parent. Its row-one support is divisible by G−1, and the opening half-gaps G and 1 fix the entire raw support to 1 mod q. Thus the corresponding prime steps are 2 mod q. The r+2 prime vertices include a gap of size 2G.

If q=3 this opening pair is impossible above 3, and the actual opening at 3 has no such pair. Otherwise q≥5 and the supporting prime block cannot contain q. If q lies inside the block, the preceding prime is at distance 2 (the preceding gap is positive, smaller than q, and 2 mod q) and the next is also at distance 2 by Bertrand. That gives three primes q−2,q,q+2, impossible modulo 3 when q>5. When q=5 the only such triple is 3,5,7; the next gap 7→11 is 4, not 2 mod 5, and there is no earlier odd prime. Thus the block would be trapped in 3,5,7 and could not contain the gap 2G. If q is first, apply Bertrand twice: the next gap and the one after that are both below 2q+2, so both are 2 because an even positive gap that is 2 mod q is either 2 or at least 2q+2. The block contains at least two gaps. If q is last, the block cannot contain a gap of length 2G>q. So r+2≤q−1, and the even height h+1 is reached by row r+1≤q−2.

A zero-toll bridge from an even height entering by row q−2 gives binary period dividing L for any dyadic L≥q−2, by parity Pascal inversion. In particular L=2^26 works for the stated q range. Use Hardy's exact comparison of the terminal word with the anchored last-black Pascal word: for such an L the XOR with its L-shift before the final endpoint is zero or a single translated Lucas word, and hence cannot contain both binary substrings 11 and 101. This step permits L larger than the least collar period, as in the largest-shift test.

## Certificate

In the actual top parity word, the XOR with shift 67,108,864 has 11 starting at zero-based offset 3 and 101 at offset 10. They are both available after reading 67,108,877 top gaps, through prime 1,339,484,623. The maximum half-gap across that entire initial block is 144. For q>524,289 (the prior covered range), a putative raw origin is ≥q+1>144, so it cannot occur at any earlier depth. For q≤524,289 use Hardy's all-depth certificate. The witness at the larger scale can therefore eliminate every factor in the larger interval, not merely every tested depth.

The segmented exact sieve below also reproduces the intermediate shifts. Its live sieve segment has 2^20 odd entries. Windows are allowed to overlap, which matters at small shifts. Each row records the offset of each forbidden word, the number of actual gaps read, the terminal prime, and the running maximum half-gap.
```js
function replay(maxK=26) {
  const lim = 1450000000, R=256, xCount=1<<20;
  const small = new Uint8Array(Math.floor(Math.sqrt(lim))+1), primes=[];
  for(let p=3;p<small.length;p+=2)if(!small[p]){
    primes.push(p);
    if(p*p<small.length)for(let j=p*p;j<small.length;j+=2*p)small[j]=1;
  }
  let prev=3,i=0,next=4,active=[],rows=[],maxGap=0;
  const anchor=[],mark=new Uint8Array(xCount);
  for(let start=5;start<lim;start+=2*xCount){
    mark.fill(0);
    const end=Math.min(lim,start+2*xCount);
    for(const p of primes){
      if(p*p>=end)break;
      let first=Math.max(p*p,Math.ceil(start/p)*p);
      if((first&1)===0)first+=p;
      for(let j=(first-start)>>1;j<xCount;j+=p)mark[j]=1;
    }
    for(let j=0,v=start;v<end;j++,v+=2)if(!mark[j]){
      let h=(v-prev)/2;
      prev=v;if(h>maxGap)maxGap=h;
      if(i<R)anchor.push(h&1);
      if(i===next && next<=2**maxK){active.push({L:next,w:""});next*=2;}
      for(let k=active.length-1;k>=0;k--){
        let z=active[k],L=z.L;
        if(i-L>=R)throw Error("insufficient window "+L);
        z.w+=(h&1)^anchor[i-L];
        let a=z.w.indexOf("11"),b=z.w.indexOf("101");
        if(a>=0&&b>=0){
          if(L>=16&&maxGap>L/4+1)throw Error("early height "+L);
          rows.push({L,a,b,d:i+1,prime:v,maxGap});
          active.splice(k,1);
          if(rows.length===maxK-1)return rows.sort((x,y)=>x.L-y.L);
        }
      }
      i++;
    }
  }
  throw Error("insufficient sieve: "+i);
}
const rows=replay();
const z=rows.at(-1);
if(z.L!==67108864||z.a!==3||z.b!==10||z.d!==67108877||
   z.prime!==1339484623||z.maxGap!==144)throw Error(JSON.stringify(z));
console.log(rows.slice(-6));
```

Archive connections used as prompts, not implications: [fixed-wheel versus actual sections](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7) distinguishes local admissibility from a consecutive block; the [one-anchor quartic reader](https://github.com/eliottcassidy2000/math/commit/ea2c5b4f07832fb9406cb6b3dd84b963f915119c) suggests reading a named displacement; [fixed-depth endpoint markers](https://github.com/eliottcassidy2000/math/commit/ad7badc9687258e3b13419b9739f2112004eef79) motivate reading the first nonconforming cell rather than treating a modular period as the answer.
