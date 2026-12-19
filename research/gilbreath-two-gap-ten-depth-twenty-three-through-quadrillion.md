# Two gap tens: depth 23 is binary through 10¹⁵

For a consecutive-prime window above 11 ending at or below 10¹⁵, suppose every ordinary gap is at most 10 and each 24-gap cone contains at most two tens. Then row 23 of the half-gap absolute-difference triangle is binary, and every later row is exactly Pascal XOR. This is a finite strengthening of the [depth-24 wheel theorem](https://github.com/eliottcassidy2000/math/blob/526f41b68f09fa01a4e28b995b00b871318295f3/research/weil-gilbreath-two-gap-tens-binary-reset-depth-24.md), not an unbounded reset or leading-one theorem.

That theorem leaves only the admissible tape below and its reverse for a nonbinary depth-23 cell:

    123432151512331332343213

The top tens are at zero-based indices 7 and 9, and the five centered half-gap symbols are the palindrome `15151`. The full directional boundary is not symmetric: row 16 on the displayed tape is `02000000`, and row 22 is `02`. Keeping the right end and deleting the leftmost gap retains apex 2 one fold earlier. The reverse tape interchanges the two ends. This is why the location of a surviving side is additional information even though the two tens have the same local neighbors.

## Exact finite exclusion

The forward span is 122. Trial division gives no all-prime tuple with a start above 11 and at most 1,000 for either orientation. For larger starts, both orientations give 54 admissible start classes modulo 6,469,693,230, using primes through 29. There are respectively 8,346,605 and 8,346,609 candidate starts with endpoints bounded by 10¹⁵. Testing each against the remaining primes through 997 leaves **zero** in either orientation. No primality test or assumption about skipped primes is needed in this larger range.

```js
const S=[0,2,6,12,20,26,30,32,42,44,54,56,60,66,72,74,80,86,90,96,104,110,114,116,122];
const P=[];for(let j=2;j<1000;j++)if(P.every(p=>j%p))P.push(j);
function prime(x){for(let j=2;j*j<=x;j++)if(x%j===0)return false;return x>=2;}
for(const [i,O] of [S,S.map(x=>122-x).reverse()].entries()){
 const good=(s,p)=>O.every(x=>(s+x)%p!==0);
 for(let a=12;a<=1000;a++)if(O.every(x=>prime(a+x)))throw Error("small start");
 let R=[0],M=1;
 for(const p of P.filter(p=>p<=29)){
  const next=[];
  for(const r of R)for(let j=0;j<p;j++)if(good(r+M*j,p))next.push(r+M*j);
  R=next;M*=p;
 }
 if(R.length!==54||M!==6469693230)throw Error("CRT count");
 const G=P.filter(p=>p>29).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+good(r,p))]);
 let total=0,hits=0;
 for(const r of R)for(let a=r;a+122<=10**15;a+=M){
  if(a<=1000)continue;total++;
  let j=0;while(j<G.length&&G[j][1][a%G[j][0]])j++;
  if(j===G.length)hits++;
 }
 if(total!==[8346605,8346609][i]||hits!==0)throw Error("wheel count");
}
```

All integer arguments in the replay are below 2⁵³. The two extreme tapes remain admissible independently at each prime; the finite exclusion therefore does not contradict their conditional Dickson realizability.
