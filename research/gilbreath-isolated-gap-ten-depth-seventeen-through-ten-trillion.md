# Depth 17 is binary through 10¹³ with isolated gap tens

For any consecutive-prime window above 7 ending at or below 10¹³, with gaps at most ten and at most one gap of ten in every eighteen raw gaps, **row 17 of half-gap differences is binary**. All later rows in the window are therefore exact Pascal XOR.

The [small-wheel exhaustive classification](https://github.com/eliottcassidy2000/math/blob/fa4e919dcb230e1dc67c1e48cd2855b543e891e2/research/gilbreath-isolated-gap-ten-binary-reset-at-depth-eighteen.md) leaves just two depth-17 nonbinary cones, reversed copies of one 102-wide pattern. The [independent larger-wheel replay](https://github.com/eliottcassidy2000/math/blob/cd6577b59cdea8d70d426d76c265daad7eb42c46/research/gilbreath-one-gap-ten-binary-reset-depth-eighteen.md) found the same two. In each orientation, the prime wheel through 19 gives 12 starting classes modulo 9,699,690. Trial division for starts above 7 and up to 1,000 finds one all-prime tuple, with forward start 11; the omitted prime 23 breaks consecutiveness. For starts above 1,000, iterate the 12 classes through 10¹³−102 and test against every prime through 997. All 12,371,529 candidates per orientation are excluded except these:

| Orientation | Start | Selected composite | Factorization |
|---|---:|---:|---|
| Forward | 1,791,615,534,671 | 1,791,615,534,679 | 30,881 × 58,016,759 |
| Reverse | 1,101,757,607,887 | 1,101,757,607,887 | 28,493 × 38,667,659 |

In the large range only compositeness is used, so no test of skipped candidates is needed there. The range is finite; both words remain admissible for the infinite problem.

```js
const F=[0,2,6,8,18,26,32,36,42,48,56,62,68,72,78,86,92,98,102];
const PP=[];for(let j=2;j<1000;j++)if(PP.every(p=>j%p))PP.push(j);
const target=[1791615534671,1101757607887];
const factors=[[3,30881n,58016759n],[0,28493n,38667659n]];
for(const [i,O] of [F,F.map(x=>102-x).reverse()].entries()){
 const good=(a,p)=>O.every(x=>(a+x)%p!==0);
 const prime=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;};
 for(let a=8;a<=1000;a++)if(O.every(x=>prime(a+x))){
  const interloper=Array.from({length:103},(_,j)=>j).find(j=>!O.includes(j)&&prime(a+j));
  if(interloper===undefined)throw Error("small consecutive start");
 }
 let R=[0],M=1;
 for(const p of PP.filter(p=>p<=19)){
  const next=[];
  for(const r of R)for(let j=0;j<p;j++)if(good(r+M*j,p))next.push(r+M*j);
  R=next;M*=p;
 }
 if(R.length!==12||M!==9699690)throw Error("CRT count");
 const G=PP.filter(p=>p>19).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+good(r,p))]);
 let examined=0, hit=[];
 for(let r of R)for(let a=r;a+102<=10**13;a+=M){
  if(a<=1000)continue;
  examined++;let j=0;while(j<G.length&&G[j][1][a%G[j][0]])j++;
  if(j===G.length)hit.push(a);
 }
 if(examined!==12371529||hit.length!==1||hit[0]!==target[i])throw Error("sieve count");
 const [j,x,y]=factors[i];
 if(x<=1n||y<=1n||x*y!==BigInt(hit[0]+O[j]))throw Error("factor");
}
```

No floating-point primality decision occurs. All integer sums and remainders in the enumeration have arguments below 2⁵³. The displayed factorizations are verified with exact integer multiplication.
