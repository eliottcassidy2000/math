# The 110-halving successor has eight exact input rails and a 257-bit cutoff

Continue the [all-modulus certificate](https://github.com/eliottcassidy2000/math/blob/271f6e214608d0b219ef00d676bc4df6a377d7c4/research/collatz-cheap-square-mark-110-passes-every-finite-modulus.md). Put x0=337777073002957017085638213877824185. The five-exponent cylinder is x=x0+2^119 j. On a cycle the first two-halving square mark has x=(144v²−1)/7. Thus it lies in this cylinder exactly when

    v² ≡ 30265843782625506451077625608092265 mod 2^115,
    v ≡ ±3 mod 7,

with x positive (for all positive v passing the pins the first bound below implies j>=0). Lift all square roots one digit at a time and combine with the two roots mod 7. There are exactly eight rails mod 7*2^115. The least v is 11127747601069161092246877215138195. It gives the first possible marked input x=2547293485846638230900644906649252605352484164987772424151443498793657, already 231 bits. This first mark is genuine, with no claim about the second one.

Now merge the eight rails in increasing v and test the second half-size square root by dividing the second marked sum by 36 and checking square residues mod 64,81,5,7,11,13,17,19,23,29,31,37. The first passing v is 76067892131419224263806957107631104403, the 2,094th candidate. Its x is 119032955245383032228237624578106421226341175025787507108903455527052283148985, which is 257 bits. Thus the entire named case is excluded below 2^256. This is a certified lower height cutoff, not a second-square witness.

The exact remaining global test agrees with [Neményi's normalization](https://github.com/eliottcassidy2000/math/blob/046bf208aac0074b8cd6f2248b8f6c9774fc73f4/research/collatz-cheap-square-gap-exponent-110-all-modulus-receipt.md). Put T=2^110, d=(T+3)/7, K=(47T+253)/63. With the second marked root 6w, the co-root equation gives (2^58 w)²−d(9v)²=K. The eight rails identify the actual allowed marked sources instead of independent local lifts.

```js
const M=1n<<115n,R=337777073002957017085638213877824185n,
      c=30265843782625506451077625608092265n;
if((9n*c-(7n*R+1n)/16n)%M)throw Error("square congruence");
let roots=[0n],m=1n;
for(let h=0;h<115;h++){
  roots=roots.flatMap(v=>[v,v+m]).filter(v=>(v*v-c)%(2n*m)===0n);
  m*=2n;
}
let rails=roots.flatMap(v=>Array.from({length:7},(_,i)=>v+BigInt(i)*M)
  .filter(v=>v%7n===3n||v%7n===4n)).sort((a,b)=>a<b?-1:1);
if(rails.length!==8||rails[0]!==11127747601069161092246877215138195n)throw Error("rails");
const mods=[64,81,5,7,11,13,17,19,23,29,31,37];
const sq=mods.map(p=>[BigInt(p),new Set(Array.from({length:p},(_,i)=>BigInt(i*i%p)))]);
const C=106874777004841868687252716109780556n,D=210288022770660518955485101333414374n;
let count=0,v0=0n,x0=0n;
outer:for(let n=0n;n<=261n;n++)for(const r of rails){
  count++;
  const v=r+7n*M*n,x=(144n*v*v-1n)/7n;
  if((x-R)%(1n<<119n))throw Error("cylinder");
  const S=C+D*((x-R)/(1n<<119n));
  if(S%36n===0n&&sq.every(([p,Q])=>Q.has((S/36n)%p))){v0=v;x0=x;break outer;}
}
if(count!==2094||v0!==76067892131419224263806957107631104403n||x0.toString(2).length!==257)throw Error("first wheel survivor");
```
