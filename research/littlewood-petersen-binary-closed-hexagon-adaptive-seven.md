# Feedback saves one Petersen hexagon: seven distinct binary reads

The [fixed closed-hexagon budget](https://github.com/eliottcassidy2000/math/blob/f1afc02446a248fedd30cd156260431032c00256/research/littlewood-petersen-hexagon-fixed-noise-color-bank.md) needs eight reads to correct one erroneous pair-sum report. **In the binary color sector, feedback reduces the exact worst case to seven, without reading any hexagon twice.**

The 16 possibilities are x∈F₂⁵ with sum zero. A legal measurement is one of ten pair sums x_i+x_j, which is precisely a closed hexagon in the [omitted-pair dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/0454f6018afca0e61b4c223b9fe381dfe68de182/research/petersen-perimeter-cycle-only-saturation.md). The sector is an actual phase on Petersen edge data: mod 4 assign each color a binary value, with even color sum zero mod 2, and choose a representative of total zero mod 4 by adding 2 to a color if needed. This preserves the reduced hexagon differences divided by two. Compare a fixed trusted pentagon record. This does not assert the same adaptive bound for all moduli or general higher-precision phases.

The information lower bound for worst-case depth d is 16(d+1)≤2^d, obtained by extending all leaves to depth d and counting the disjoint honest or single-lie transcripts of each color word; d=6 fails. For the upper bound use the reproducible exact tree construction below. With h queries left, a state of a candidates with no lie spent and b with one spent has capacity requirement (h+1)|a|+|b|≤2^h. For each unused pair, the two possible answers update the two candidate sets by retaining those consistent with their current lie budget. The program constructs a depth-seven tree and checks all 128 combinations of input word and lie position, including no lie.

```js
const pop=n=>{let c=0;while(n){n&=n-1;c++;}return c;};
const vals=Array.from({length:32},(_,i)=>i).filter(x=>!(pop(x)%2));
const Q=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)
  Q.push(vals.reduce((a,v,s)=>a|(((v>>i^v>>j)&1)<<s),0));
const J=65535,memo=new Map();
function go(a,b,h,u){
  // a: no lie used; b: one lie used.
  if(pop(a|b)<=1)return {leaf:a|b};
  if(!h||(h+1)*pop(a)+pop(b)>(1<<h))return null;
  const key=[a,b,h,u].join(',');
  if(memo.has(key))return memo.get(key);
  for(let i=0;i<Q.length;i++)if(!(u>>i&1)){
    const q=Q[i],c=q^J,n=u|(1<<i);
    const one=go(a&q,(b&q)|(a&c),h-1,n);
    if(!one)continue;
    const zero=go(a&c,(b&c)|(a&q),h-1,n);
    if(zero){const v={i,zero,one};memo.set(key,v);return v;}
  }
  memo.set(key,null);return null;
}
const T=go(J,0,7,0);
if(!T||go(J,0,6,0)!==null)throw Error("depth");
let checked=0;
for(let s=0;s<16;s++)for(let lie=-1;lie<7;lie++){
  let t=T,seen=0,d=0;
  while(!('leaf' in t)){
    if(seen>>t.i&1)throw Error("repeat");
    seen|=1<<t.i;
    const a=((Q[t.i]>>s)&1)^Number(d===lie);
    t=a?t.one:t.zero;d++;
  }
  if(t.leaf!==(1<<s)||d>7)throw Error("wrong decode");
  checked++;
}
console.log(checked); // 128
```

This result audits reconstruction in the Petersen auxiliary model, not cancellation for actual primes.
