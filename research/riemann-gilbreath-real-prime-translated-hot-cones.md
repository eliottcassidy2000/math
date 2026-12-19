# Actual prime witnesses for translated hot cones and parity ambiguity

This continues the [bounded-gap arithmetic cooling table](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md) and its [finite prime exclusions](https://github.com/eliottcassidy2000/abstract-structures/blob/bf556cd392c985507439d61ec9778f50bdb1a7d7/abstract-concepts/gilbreath-two-gap-terminal-prime-exclusion-through-quadrillion.md). A word of width w has w half-gaps and final depth w−1. "Translated" below means shift the window by one actual prime, so the two words overlap on w−1 gaps. It does not mean replacing the primes by an unverified arithmetic progression of starts.

## Same hot height after shifting the window

The shortest formed case is width two: the consecutive primes 53,59,61,67 have half-gaps (3,1,3); both adjacent first differences are 2. The intervening odd offsets 2,4,10,12 are composite on the entire start class 53 mod 30, once their values exceed 5. This is a certificate of interloper exclusion, not a guarantee that all four marked sites stay prime on that class.

A deeper witness starts at **1,225,061**, with half-gaps
```
3 3 3 4 3 2 1 5 1 3 3 2 1
```
Both overlapping width-12 windows have apex 2 (depth 11). On the union the next apex is |2−2|=0: translation preserves the hot height while enlarging the cone by one cell cools it. There is a single ordinary gap exceeding eight, and the cap is ten.

The prime offsets are 0,6,12,18,26,32,36,38,48,50,56,62,66,68. Trial division verifies all 14 marked values. Every odd interloper has a fixed proper divisor, given as (offset,divisor):
```
(2,7) (4,3) (8,587) (10,3) (14,5) (16,3) (20,11) (22,3)
(24,5) (28,3) (30,7) (34,3) (40,3) (42,11) (44,5) (46,3)
(52,3) (54,5) (58,3) (60,41) (64,3)
```
The same compositeness follows for every positive start congruent to 1,225,061 modulo 55,594,770. No infinitely many prime starts are asserted.

An exact sieve of consecutive primes through 10^8, with at most two gaps >8 and with the exception budget imposed on the *whole overlapping pair*, finds maximum equal-hot translated width 12 for ordinary gap caps 10,12,14. Without the translation condition, the maximum widths are 12,12,13. The last is witnessed at 28,023,503, with half-gaps (7,2,4,2,7,2,1,2,3,4,3,2,3). Thus the extra translation condition is not automatic.

## Same parity and earlier left heights do not read the first late crossing

Here are two width-seven words of consecutive primes, from starts 967 and 6967. The half-gap parity tape, and consequently the full parity triangle, is identical. The left boundary agrees before the final read, including all its already formed heights.

| Start | Half-gaps | Left boundary, depths 0–6 |
| ---: | --- | --- |
| 967 | 2,3,3,4,3,6,2 | 2,1,1,0,1,0,0 |
| 6967 | 2,3,3,4,3,2,6 | 2,1,1,0,1,0,2 |

The first height of two *after the raw row* occurs at depth six for the second word and never occurs within the first cone. Even the unordered gap multiset matches. The right parent at depth five is respectively 0 and 2, so its height comparison against 2 separates the cases, while its parity does not. These are actual prime words, not just admissible masks. This is a lower bound for the observation bank specified here, not for all possible adaptive banks.

This distinguishes a shifted height read, a common endpoint, and a first crossing. It is the same bookkeeping distinction made by the marked Collatz wedge, not a new bound for the unrestricted prime wall.

## Exact finite replay

Setting X=10^8 reproduces the census. The advancing diagonal update keeps all current boundary heights exactly, then inserts one extra half-gap just far enough to read the one-place translate.
```js

const X=100000000,s=new Uint8Array(X+1);for(let p=2;p*p<=X;p++)if(!s[p])for(let j=p*p;j<=X;j+=p)s[j]=1;
const P=[];for(let x=3;x<=X;x+=2)if(!s[x])P.push(x);
const gaps=P.slice(1).map((x,i)=>(x-P[i])/2),caps=[5,6,7], res=caps.map(()=>({one:null,two:null}));
for(let i=0;i<gaps.length;i++){
 let errors=0,max=0,diags=[], prev=[null,null,null];
 for(let w=1;w<=34&&i+w<=gaps.length;w++){
  const g=gaps[i+w-1];max=Math.max(max,g);errors+=+(g>4);
  if(max>7||errors>2)break;
  let v=g;for(let j=0;j<w-1;j++){const u=diags[j];diags[j]=v;v=Math.abs(v-u);}diags[w-1]=v;
  // record a hot cone starting at i, then check one-place translate using its extra gap
  if(v<2)continue;
  for(let z=0;z<caps.length;z++)if(max<=caps[z]){
   if(w>(res[z].one?.w??0))res[z].one={p:P[i],w,v,gaps:gaps.slice(i,i+w)};
   if(i+w>=gaps.length||gaps[i+w]>caps[z]||errors+(gaps[i+w]>4)>2)continue;
   let next=gaps[i+w];for(let j=0;j<w-1;j++)next=Math.abs(next-diags[j]);
   if(next===v&&w>(res[z].two?.w??0))res[z].two={p:P[i],w,v,gaps:gaps.slice(i,i+w+1)};
  }
 }
}
console.log(res);

```
