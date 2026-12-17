# Rank the complement, not the desired sites

For the [sharp span-116 and 176 trigram templates](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md), enumerate CRT start phases preserving every prescribed site through prime 19. Then score each surviving phase by the number of **unwanted even interior offsets guaranteed composite** for a start larger than 19. Between odd primes all odd offsets are already dealt with by 2; the denominator counts only even holes. A hole counts once even if several primes kill it.

| Test | Allowed phases | Maximal coverage (number of phases) |
|---|---:|---|
| span 116 A, separate | 1920 | 38 of 48 (31) |
| span 116 B, separate | 1200 | 39 of 48 (1) |
| span 176 A, separate | 3024 | 61 of 78 (3) |
| span 176 B, separate | 3024 | 62 of 78 (2) |
| span 116 A first, B at +180 | 32 | (36,37) (2); (37,36) (7) |
| span 116 B first, A at +450 | 18 | (36,36) (1) |
| span 176 shared phase | 588 | (60,60) (2) |

Separate optimization is not compatible with the smallest joint separation. At +180 improving the first count from 36 to 37 costs one hole on the second window on the frontier. At a common phase for span 176 the two independent maxima cannot be reached, but 60 is simultaneously attainable on each. “Shared phase” means a common residue modulo the wheel, not a claim of two different prime windows at the identical integer start.

The known A18 near-hit at 4,765,372,877 clears 37 out of 48 via this wheel. Exactly 152 of the 1920 legal phases kill all three of its specific extras (20, 56, 72). These are prioritization marks for a future segmented sieve, not primality or consecutiveness certificates; filtering exclusively to top phases would not be exhaustive.

Proof and exact replay: for desired offsets S and an odd p, allow every residue r except -S mod p. The bit mask of that choice is precisely the set of holes h with r+h=0 mod p. Independent CRT assembles those choices; union (not sum) counts what the wheel certifies. For paired starts use a single choice r at each p with the second desired set shifted. Keep both masks when taking the Pareto frontier.

```js
const P=[3,5,7,11,13,17,19];
const offsets=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
const holes=H=>Array.from({length:H.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!H.includes(x));
const pop=m=>{let n=0;while(m){m&=m-1n;n++;}return n;};
function rank(H,J=null,shift=0){
 const U=holes(H), V=J?holes(J).map(h=>h+shift):[];
 const S=[...H,...(J?J.map(h=>h+shift):[])];
 const masks=P.map(p=>Array.from({length:p},(_,r)=>r)
  .filter(r=>!S.some(h=>(r+h)%p===0)).map(r=>[r,...[U,V].map(w=>w.reduce(
   (m,h,j)=>m|((r+h)%p===0?1n<<BigInt(j):0n),0n))]));
 let tab=new Map(), allExtras=0;
 const em=U.reduce((m,h,j)=>m|([20,56,72].includes(h)?1n<<BigInt(j):0n),0n);
 function walk(i,x,y){if(i===P.length){
  const k=[pop(x),pop(y)].join();tab.set(k,(tab.get(k)||0)+1);
  if((x&em)===em)allExtras++;return;
 }for(const [,a,b] of masks[i])walk(i+1,x|a,y|b);}
 walk(0,0n,0n);
 let pairs=[...tab].map(([k,n])=>[...k.split(',').map(Number),n]);
 return {total:pairs.reduce((a,z)=>a+z[2],0),allExtras,front:pairs.filter(([x,y])=>
  !pairs.some(([a,b])=>a>=x&&b>=y&&(a>x||b>y))).sort((a,b)=>a[0]-b[0])};
}
const A=b=>offsets([1,2,4,6,b,2,4,b,2,1]);
const B=b=>offsets([1,2,4,b,2,4,6,b,2,1]);
const cases=[[A(18)],[B(18)],[A(33)],[B(33)],[A(18),B(18),180],[B(18),A(18),450],[A(33),B(33),0]];
for(const c of cases)console.log(rank(...c));
```
