# Every depth-64 corridor class passes the late dyadic square gate by step 18

Take the positive shortcut Collatz map, x=507+512u, u=1 mod 3^14, x≥27584393904123, and condition on no descent and no `111` through time 64. Start inspecting named landings at time 14. **Every** one of the 74,130 dyadic classes has a landing by time 18 with a fresh possible incoming edge and a square raw chord modulo 4096. The first such times are exactly 14, 16, and 18, with counts 46,035, 24,708, and 3,387. In all three cases the chord is **odd and 1 mod 8**, hence a square in the full 2-adics, not just a low-resolution false positive. Step 18 is sharp. It follows that the [10.2389% forward dyadic cover](https://github.com/eliottcassidy2000/math/blob/2b4f4c169c4d08f726daa3574c5b32bb19716bca/research/ramanujan-collatz-dyadic-square-chord-middle-band-one-register.md) on the *unconditioned* forward continuation has no exclusion power by itself on the depth-64 corridor.

## Add odd constant locks before opening the inverse tree

For a word let T^j(x)=(Ax+C)/B, B=2^j. At an odd prime p dividing A+B, the raw chord is the constant C/B mod p regardless of x. The first step-18 candidates occur in three equally sized groups. Their constant raw chords are nonsquare at p=5, at p=29, and at both p=13 and p=29, respectively. Thus **none of the 3,387 first step-18 candidates is a square over the integers**. At the first step-16 candidates, two of the three groups are similarly vetoed at 7 and 37. This tests the named chord once, before searching any reverse word.

If we impose these constant locks at all odd primes through 37 at each eligible landing, the first passing times become **14, 16, 19, 21, 24**, with respective counts **46,035; 8,236; 14,214; 2,258; 3,387**. Step 24 is sharp *for this screen*. Thus even this strengthened local forward screen cannot by itself exclude a whole depth-64 class. A square test passing at a landing says nothing about an actual integer square or a smaller reverse source.

## Exact replay

The first nine parities are `110110110`. Thereafter enumerate the 55-bit extensions with no `111` and with slope 3^k/2^j greater than one at each prefix. This is the actual no-descent test above the stated min: at the first below-one slope, the normalised additive correction is the sum of terms 1/(2λ_i) at earlier odd steps, where λ_i is the forward slope there. There are at most 64 terms, each below 1/2 before the first crossing. At times ≤64 the ratio λ/(1−λ) for any slope λ<1 is below 40 (the exact check is in the replay); thus a below-one slope really drops for x≥1280. Conversely a slope above one never drops, since the additive correction is nonnegative.

Each word gives one residue for y_9 modulo 2^55 by lifting the next parity one bit at a time. Since y_9=T^9(507)+729u, invert 729 to get the unique u mod 2^55, fixing x mod 2^64. Through time 52 this determines the landing modulo 4096. Hence these are complete finite class counts, not a finite search over seed heights. An example class attaining the first dyadic gate at 18 is u≡24348274121301805 mod 2^55; one attaining the stronger gate at 24 is u≡16716823774729517 mod 2^55. Each class has infinitely many lifts satisfying the original ternary phase by CRT.

```js
const L=55,M=1n<<55n,mask=M-1n, mod4096=4095n;
function T(y){return y%2n?(3n*y+1n)/2n:y/2n;}
let y0=507n;for(let j=0;j<9;j++)y0=T(y0);
let inv=1n;for(let j=0;j<7;j++)inv=(inv*(2n-729n*inv))&mask;
const sq=new Set(Array.from({length:4096},(_,i)=>BigInt(i*i%4096)));
const byword=new Map,locks=new Map(),histogram=new Map,dyadic=new Map;let best=0,examples=[],total=0;
const p3=[1n],p2=[1n];for(let i=1;i<=66;i++){p3.push(3n*p3.at(-1));p2.push(2n*p2.at(-1));}
function visit(d,b,z,a,k,r){
 if(d===L){
   const u=((b-y0)*inv)&mask;
   const x=507n+512n*u;let n=x,e=0,first=0,df=0,w='',A=1n,B=1n,C=0n;
   for(let j=1;j<=52;j++){
     if(n%2n){n=(3n*n+1n)/2n;e=0;A*=3n;C=3n*C+B;w+='1';}else{n/=2n;e^=1;w+='0';}B*=2n;
     if(j>=14&&!e&&sq.has((x+n)&mod4096)){if(!df){df=j;if(((x+n)&7n)!==1n)throw Error('not an odd dyadic square');dyadic.set(j,(dyadic.get(j)??0)+1);}let P=byword.get(w);if(!P){P=[];for(const p of [5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if((A+B)%p)continue;const v=new Set;for(let r=0n;r<p;r++)v.add((r*r*B)%p);if(!v.has(C%p))P.push(Number(p));}byword.set(w,P);}if(j===df){let id=j+':'+P.join(',');locks.set(id,(locks.get(id)??0)+1);}if(P.length)continue;first=j;break;}
   }
   histogram.set(first,(histogram.get(first)??0)+1);total++;
   if(!first)return;
   if(first>best){best=first;examples=[];}
   if(first===best&&examples.length<8)examples.push(u);
   return;
 }
 for(const bit of [0,1]){
  if(bit&&r===2)continue;
  if(p3[6+k+bit]<=p2[10+d])continue;
  const t=(z+BigInt(bit))&1n,y=z+a*t;
  visit(d+1,b+p2[d]*t,T(y),bit?3n*a:a,k+bit,bit?r+1:0);
 }
}
visit(0,0n,0n,1n,0,0);
if(total!==74130||best!==24||[14,16,18].map(i=>dyadic.get(i)).join()!=="46035,24708,3387"||
[14,16,19,21,24].map(i=>histogram.get(i)).join()!=="46035,8236,14214,2258,3387"||
locks.get("18:5")!==1129||locks.get("18:29")!==1129||locks.get("18:13,29")!==1129)throw Error("marked clocks");
for(let j=1;j<=64;j++){let B=2n**BigInt(j),A=1n;while(3n*A<B)A*=3n;if(A>=40n*(B-A))throw Error("finite carry bound");}
```

## Square rivals are a separate terminal test

The [first-thirteen square-chord frontier](https://github.com/eliottcassidy2000/math/blob/e039470e046dcb2e75e97667a1e546ceb6fa1e03/research/collatz-first-thirteen-named-square-chord-all-length-under-018-percent.md) had no stopping cylinder through length 42. Therefore the penultimate one-step square-parent condition cannot remove any already stopped cylinder in that computation. For an all-length search for a smaller **square** rival, one can instead normalize its terminal word. Strip paired terminal E steps from any even square: it remains a smaller square, the reverse path is shorter, and the fresh initial edge is unchanged (an all-E word never contracts). Thus a shortest square rival may be taken odd. For reverse words of length at least three, the last three letters alone fix the endpoint mod 8 because the composite slope is 0 mod 8. In order EEE, EEO, EOE, EOO, OEE, OEO, OOE, OOO the residues are 0, 5, 2, 3, 4, 1, 6, 7. Only **OEO** can end in an odd square. Its input w obeys w≡2 mod 9, its output is (8w−7)/9, and a smaller rival requires w<(9x+7)/8. This near-wall gate is a necessary terminal test, not a statement that all earlier nonsquare branches can be pruned; they may lead to square descendants.
