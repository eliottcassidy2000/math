# Width seven: choosing the bank after the trusted transcript

The [fixed-bank result](https://github.com/eliottcassidy2000/abstract-structures/blob/550a35f2e408dba143d7c4823265e6792eab1ea7/abstract-concepts/gilbreath-width-seven-first-hit-fixed-second-bit-bank.md) needs six fresh reads against one lie when a single bank must serve every transcript. If the bank is chosen **after reading the trusted transcript**, the exact worst-case budget is **3**. No feedback during the fresh reads is needed.

Use precisely the same model: seven consecutive ordinary prime gaps at a start above 7, each at most 14, at most two above 8. Divide gaps by two. At every cell of the absolute-difference triangle its parity is trusted, as is every adjacent order sign (including ties). The target is the first positive depth where the left entry exceeds 1, or no such depth. A fresh read is a distinct physical cell's second binary bit.

**In fact the sharp worst-case budget with `t` arbitrary fresh lies is `2t+1` for `0≤t≤3`. With four lies even reading all 28 cells fails.**

## Fibers and sharpness

The 3–5–7 wheel checks every marked prime site and leaves 10,146 words in 10,070 trusted fibers. Exactly 34 fibers have more than one target, and each such fiber has exactly two words. The counts by distance between their complete second-bit words are 7:9, 10:12, 11:6, 12:3, 13:1, 14:1, 15:1, 16:1. The other fibers need no fresh reads. On the ambiguous fibers choose any `2t+1` disagreements and majority-decode after normalizing each read to the two candidate bits.

For the lower bound, the fixed-bank paper's consecutive starts 11,797,553 and 3,814,703 have identical trusted transcripts and first-hit labels none and 6. The seven differing cells are exactly the right boundary `(d,6−d)`. Up to `2t` reads, even a feedback protocol can be answered identically on shared bits and alternately as each candidate on disagreements, producing at most `t` lies for either. For four lies, a complete binary transcript at distances 3 and 4 from the two words defeats every protocol, even with feedback and without needing to adapt the lie positions. The same fixed wrong cell reports model is meant throughout; a physical reread is disallowed.

This separates the cost of selecting a bank from the cost of adapting to noisy answers. It connects Cauchy's [two-order swap](https://github.com/eliottcassidy2000/math/blob/ea525d57e9dfa3ab630dd1cd93587d8251dd9252/research/cauchy-gilbreath-seven-gap-noisy-swap-synchronous-translation.md), where the inventory identifies the candidate pair, to the trusted sign-and-parity bank, where the whole bounded model decomposes into two-word ambiguous fibers. It does not cover larger caps or the prime-2 wall.

## Independent replay (JavaScript)

This enumerates gap words once with a 48-bit wheel phase mask, not by traversing each start residue independently.

```js
const units=Array.from({length:105},(_,j)=>j).filter(x=>x%3&&x%5&&x%7);
const live=Array.from({length:105},(_,o)=>units.reduce((r,x,i)=>{const y=x+o;return y%3&&y%5&&y%7?r|(1n<<BigInt(i)):r},0n));
const G=new Map();let words=0;
function measure(w){
 let h=w.slice(), a=[], b=[], hit=-1,mask=0,j=0,d=0;
 while(h.length){
  a.push(h.map(x=>x%2).join(''));
  for(const x of h)mask|=((x>>1)&1)<<j++;
  if(d&&hit<0&&h[0]>1)hit=d;
  const t=h.slice(1).map((x,i)=>x-h[i]);b.push(t.map(x=>Math.sign(x)+1).join(''));h=t.map(Math.abs);d++;
 }
 return [a.join('.')+'/'+b.join('.'),mask,hit];
}
function gen(w,s,k,phases){
 if(w.length===7){
  words++;const [a,b,c]=measure(w),g=G.get(a)||[];
  g.push([b,c]);G.set(a,g);return;
 }
 for(let x=1;x<=7;x++){
  const c=k+Number(x>4),q=(s+2*x)%105,p=phases&live[q];
  if(c<=2&&p)gen([...w,x],q,c,p);
 }
}
gen([],0,0,live[0]);
const hist={};let ambiguous=0,min=28;
for(const g of G.values()){
 if(g.every(x=>x[1]===g[0][1]))continue;
 if(g.length!==2)throw Error('fiber');
 ambiguous++;
 const distance=(g[0][0]^g[1][0]).toString(2).replace(/0/g,'').length;
 hist[distance]=(hist[distance]||0)+1;min=Math.min(min,distance);
}
if(words!==10146||G.size!==10070||ambiguous!==34||min!==7)throw Error('census');
const w=[3,4,2,4,5,6,3], v=[3,4,2,4,5,6,1];
function prime(x){if(x<2)return false;for(let k=2;k*k<=x;k++)if(x%k===0)return false;return true}
for(const [start,word] of [[11797553,w],[3814703,v]]){
 let x=start;if(!prime(x))throw Error('start');
 for(const gap of word){for(let j=1;j<2*gap;j++)if(prime(x+j))throw Error('interloper');x+=2*gap;if(!prime(x))throw Error('site');}
}
const a=measure(w),b=measure(v);
if(a[0]!==b[0]||a[2]!==-1||b[2]!==6||(a[1]^b[1]).toString(2).replace(/0/g,'').length!==7)throw Error('witness');
// For four lies the binary midpoint fits both complete read words.
let mid=a[1],diff=a[1]^b[1];for(let i=0;i<3;i++){const l=diff&-diff;mid^=l;diff^=l;}
if((mid^a[1]).toString(2).replace(/0/g,'').length!==3||(mid^b[1]).toString(2).replace(/0/g,'').length!==4)throw Error('midpoint');
console.log({words,fibers:G.size,ambiguous,hist});
```
