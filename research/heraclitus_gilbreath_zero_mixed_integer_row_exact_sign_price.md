# Every zero-mixed integer output row, with its exact sign price

The [integer cancellation reference](https://github.com/eliottcassidy2000/math/blob/72730b6fdea03661a670d19f8b56878a680d971f/research/gilbreath-all-order-invisible-cancellation-reference.md) and [zero-mixed rank/price theorem](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md) count signs or ranks. Instead prescribe the **entire signed integer coefficient row**. At dyadic P≥8 there are exactly (12^{P/4}) possible rows with zero mixed fourth-bit span. At single rank r the count is `binom(P/4,r) · 4^(P/4−r) · 8^r`. Every such row has its own exact sign price, computed independently on blocks of eight coordinates.

## The output alphabet

Index Pascal rows backward from the apex by n, with final gate row P−2 and source coefficient row P−1. Zero mixed span forces all invisible downstream counts at heights at least two to vanish exactly by the cited theorem. The signed nonzero entries in gate row P−3 occur in runs of two, at positions (4t,4t+1); their values (a,b) can now be arbitrary signs (not required to alternate). The next signed row has pattern ((A,B,C,0)) on that block: (A,C\in\{+1,-1\}), and B is zero if a,b disagree or a freely signed 2 if they agree. The source sums yield exactly

```
(A, A+B, B+C, C)   with A,C ∈ {−1,+1}, B ∈ {−2,0,+2}.
```

All choices of A,B,C in all four-site blocks are independent. There are four possibilities with B=0 and eight with B≠0. The latter blocks are exactly the surviving height-one effects, hence count the rank. The whole coefficient row reveals the alphabet uniquely; e.g. recover B by subtracting the first entry from the second. This counts output rows across references, not the distinct outputs reached by invisible edits in one fixed reference.

## Exact minimum number of negative signs for a prescribed row

There is a fixed base cost (3^{d-1}-3P/4) through gate row P−5, as in the zero-mixed price theorem. Each pair of four-site blocks next receives unsigned-from-sign-gates inputs (s,-s) with (s\in\{+1,-1\}) in the two occupied positions of row P−4. Indeed row P−5 has runs of four, and the alternating signs in each run have opposite endpoints. Its starting signs may be chosen independently at the base cost: the preceding even row contributes two copies of one sign to each adjacent pair, and forced alternation costs one sign per pair regardless of the chosen orientation.

For one desired block, let (E(A,B,C;s)) be its additional cost if the signed input in row P−4 is already s. When B=0 the two signs in row P−3 must disagree. This costs one, and matching the two outer signs costs one more iff A=C, so (E=1+[A=C]). When B≠0 the pair must agree at a sign w. The cost is
`2[w≠s]+[A≠w]+[C≠w]+[sign B≠w]`.
If t is the number of disagreements of A,C,sign B with s, the minimum over w is `min(t,5−t)`, namely 0,1,2,2 for t=0,1,2,3.

One may either leave the input s or flip it in row P−4 at cost one. Thus the effective cost `E*(s)=min(E(s),1+E(−s))` is unchanged for B=0; for B≠0 its four possibilities are 0,1,2,1. For each pair of blocks add

```
min(E*_left(+1)+E*_right(−1), E*_left(−1)+E*_right(+1)).
```

This gives exactly the minimum: all earlier forced signs already pay the base lower bound, subsequent rows cannot help another block, and the independent orientations and local minimizers realize every choice. Invisible reference signs multiplying zero are never required at an optimum. In particular for complete cancellation (every B=0), the price is (3^{d-1}-P/2) plus the number of four-site blocks with A=C. This refines the unprescribed minimum: a constant coefficient row costs an additional P/4 signs, while minimum-cost rows are precisely repeated opposite-sign pairs in every block.

The joint enumerator by minimum excess sign cost (X) and rank (Y) is the following polynomial to the power P/8, shifted by the fixed base cost:

```
(4X²+8X³+4X⁴) + Y(8X+32X²+24X³) + Y²(2+14X+30X²+18X³).
```

Each coefficient follows by enumerating the 12 choices in each of the two blocks in the displayed price test; no whole-board enumeration is required.

## Exact small replay

Width eight has one pair of blocks and 144 distinct integer rows. Enumerate the 19 visible gate signs and the only relevant invisible signs in the last row; earlier invisible signs multiply zero if the mixed span is zero. The replay matches the sharp cost for every row.

```js
function check8(){
 const states=new Map();
 for(let q=0;q<1<<19;q++){
  let v=[],r=0,bl=true;
  for(let n=0;n<=6;n++){
   let U=[];
   for(let i=0;i<=n;i++){
    let a=n?((v[i]||0)+(v[i-1]||0)):1;
    const live=(i&n)===i;if(!live&&n<6&&(a&3)){bl=false;break;}
    U.push(live&&((q>>r++)&1)?-a:a);
   }
   if(!bl)break;v=U;
  }
  if(!bl)continue;
  const z=Array.from({length:8},(_,i)=>(v[i-1]||0)+(v[i]||0));let c=0;
  for(let x=q;x;x&=x-1)c++;
  const k=z.join();if(!states.has(k)||states.get(k)>c)states.set(k,c);
  // Invisible signs at the last row can flip a nonzero even entry freely, at unit cost.
  for(let t=1;t<4;t++){
   let w=v.slice(),b=c;
   for(let j=0;j<2;j++)if((t>>j&1)&&w[4*j+1]){w[4*j+1]*=-1;b++;}
   const z=Array.from({length:8},(_,i)=>(w[i-1]||0)+(w[i]||0)).join();
   if(!states.has(z)||states.get(z)>b)states.set(z,b);
  }
 }
 const E=(A,B,C,s)=>{
  if(!B)return 1+Number(A===C);
  let m=Number(A!==s)+Number(C!==s)+Number(Math.sign(B)!==s);
  return [0,1,2,1][m];
 };
 for(const [s,c] of states){let a=s.split(',').map(Number),z=[];
  for(let i=0;i<8;i+=4){let A=a[i],B=a[i+1]-A,C=a[i+3];if(a[i+2]!==B+C)throw Error('template');z.push([A,B,C]);}
  let x=3+Math.min(E(...z[0],1)+E(...z[1],-1),E(...z[0],-1)+E(...z[1],1));
  if(x!==c)throw [s,x,c];
 }
 if(states.size!==144)throw states.size;
 console.log({width:8,integerRows:states.size});
}
check8();
```

This is a statement about frozen coefficient transport. It does not say which minimum sign assignments are realized by integer gap tapes, let alone consecutive primes.
