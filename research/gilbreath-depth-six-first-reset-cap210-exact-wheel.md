# The cap-210 depth-six wheel: exactly 80 admissible gaps

At the first possible homogeneous reset, the [cap-below-210 result](https://github.com/eliottcassidy2000/math/blob/42e8c6f1597a2528898eb792d2fdfddb0704e773/research/littlewood-gilbreath-depth-six-wheel-profile-below-210.md) changes sharply. With all consecutive prime gaps at most 210 and the first prime above 97, **at most 80 gaps (74 consecutive saturated windows) are possible**. For wheel-admissible tapes the bound is attained by exactly two words, one the reverse of the other. No prime occurrence is claimed. Dickson's conjecture would realize both as consecutive-prime tapes via the skipped-offset CRT construction in the linked note.

A window here is seven successive gaps; *saturated* means that its sixth absolute-difference apex is the positive range of those seven gaps. The [exact near-range theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/ea1df68c3d7a9528b4ba9e86c20ede94dfcd9d/abstract-concepts/gilbreath-near-range-stability-exponential-sharp-base.md) forces its entries onto the two extreme heights at zero deficit. Their binary labels satisfy
```
b_i xor b_(i+2) xor b_(i+4) xor b_(i+6) = 1.
```
This is Pascal parity; for two heights this condition is also sufficient. Until a homogeneous six-gap overlap appears, both heights occur in every overlap and the recurrence is forced. Subtracting the equations two steps apart gives period eight. A homogeneous six-gap overlap makes a seven-prime arithmetic progression; its gap is divisible by 2·3·5·7=210, so only the height 210 can reset.

Let A mean six copies of 210. Starting from A, if the next gap b is different from 210, its next forced local symbols are another b followed by A. One checks the eight forced positions directly from the displayed parity rule. This is a return to the original homogeneous state and allows a new choice of b. A complete pair b,b requires 3|b (the three endpoints otherwise cover every mod-3 class), but an isolated b at a truncated boundary requires only evenness. Reversing the recurrence shows that before the first A one may see only a suffix of `210,210,210,210,210,b,b`: an eighth earlier gap would force another homogeneous overlap. Thus the search covers every initial phase, every reset choice, and both partial boundaries. For words without any reset one tests the small period-eight bank, now including height 210 and explicitly forbidding homogeneous six-overlaps.

## Extremal words

Start with three copies of 210. Then take the following ten pulse heights in order:
```
60,162,150,174,150,36,174,96,84,126.
```
Use each height twice. Put six copies of 210 between successive pulse pairs, and finish with three copies of 210. This gives 80 gaps over span 15,024. Reversal is the second word. Both words pass every prime through 97, and all larger primes are harmless for their 81 endpoints. A direct replay checks the absolute-difference apex in all 74 windows of each.

## Reproducible finite upper certificate

Run the following JavaScript. It prunes as soon as the visited endpoint residues fill any prime modulus. The full search from normalized starts has 274 surviving starts and 68,722 reached reset states. The horizon check is never hit; its asserted failure is part of the certificate, so the search does not silently truncate a potential longer word. The no-reset wheel needs only primes through 29.

```js
const primes=L=>Array.from({length:L-1},(_,i)=>i+2).filter(p=>{
  for(let d=2;d*d<=p;d++)if(p%d===0)return false;
  return true;
});
const ps=primes(97), all=ps.map(p=>(1n<<BigInt(p))-1n);
const bits=Array.from({length:21501},(_,i)=>ps.map(p=>1n<<BigInt(i%p)));
const initial=[0,ps.map(()=>1n)], A=Array(6).fill(210);
const evens=Array.from({length:104},(_,i)=>2*(i+1));
const lows=evens.filter(b=>b%3===0);
function advance(state,g){
  const [x,old]=state,y=x+g,next=[];
  for(let j=0;j<ps.length;j++){
    const mask=old[j]|bits[y][j];
    if(mask===all[j])return null;
    next.push(mask);
  }
  return [y,next];
}
let max=0,winners=new Set(),visits=0;
function record(word){
  if(word.length>=100)throw Error("unresolved horizon");
  if(word.length>max){max=word.length;winners.clear();}
  if(word.length===max)winners.add(String(word));
}
function seek(state,word){
  visits++; record(word);
  for(const b of evens){
    let z=state,v=word;
    for(const g of [b,b,...A]){
      z=advance(z,g);
      if(!z)break;
      v=[...v,g]; record(v);
    }
    if(z)seek(z,v);
  }
}
const seeds=[A,...evens.map(b=>[b,...A])];
for(const b of lows){
  const left=[...Array(5).fill(210),b,b,...A];
  for(let l=2;l<=7;l++)seeds.push(left.slice(7-l));
}
let starts=0;
for(const pre of seeds){
  let z=initial;
  for(const g of pre){z=advance(z,g);if(!z)break;}
  if(z){starts++;seek(z,pre);}
}
if(max!==80||winners.size!==2||starts!==274||visits!==68722)throw Error("reset check");

const P=primes(29).slice(1);
let max0=0;
for(let v=4;v<=210;v+=2)for(let u=2;u<v;u+=2)for(let m=1;m<255;m++){
  const b=i=>(m>>(i%8))&1;
  if(![0,1].every(i=>b(i)^b(i+2)^b(i+4)^b(i+6)))continue;
  let k=0,x=0;const masks=P.map(()=>1);
  for(;k<81;k++){
    if(k>=5&&[1,2,3,4,5].every(i=>b(k-i)===b(k)))break;
    x+=b(k)?v:u;
    P.forEach((p,j)=>masks[j]|=1<<(x%p));
    if(P.some((p,j)=>masks[j]===2**p-1))break;
  }
  max0=Math.max(max0,k);
}
if(max0!==27)throw Error("nonreset check");
```

The sharp jump from 27 to 80 is caused by the first reset and the ability to vary pulse heights while retaining the same anchor. It does not make an unmarked leading-wall failure any closer to saturation and is not a proof of Gilbreath's conjecture.
