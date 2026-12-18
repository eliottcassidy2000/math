# The height-seven 0110 tests still have an exact CRT survivor product

Take the [least-gap fifth-split adjacency chart](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md), with m=25339+24576t, second source p=45217+49152t, and t divisible by 8 as in the [forward descent test](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md). Impose the following two local requirements, using the same t and same ceiling:

* With 20 known binary digits of t, both forward probes have no site below m and no known odd input at or above 7m. This determines 33 shortcut moves from m and 34 from p, including the no-descent check at their final outputs.
* Both sources admit 18 odd predecessors entirely in [m,7m), all units modulo 3.

**Exact eventual result:** 64,704 classes modulo 406,239,826,673,664 pass both requirements, about 1.59275×10^−10 of all t. This does not assert that any class contains a cycle. It shows why merely combining these finite forward and reverse reads at cap seven cannot close the chart.

## Factorization and the 144 / 1440 test

Forward compilation restricts only t mod 2^20: there are 16 eventual residues, all 0 mod 32. Every inequality in the forward trace is affine on a binary cylinder and its eventual sign is the slope sign, with the constant term breaking ties. This gives exact eventual support, not an upper estimate from counting words.

In the reverse test, branch with predecessors (2^e x−1)/3 and retain the same lower and upper height inequalities. Only e<=4 is possible, since e>=5 already sends a predecessor of a site >=m above 7m. All surviving reverse paths at 18 levels have modulus 8·3^17 and no finite upper endpoint. After one further ternary split enforcing that both final predecessor sites are units, take the **union** over reverse paths. The union contains 4,044 distinct classes mod 8·3^18, not 4,327 classes (the latter counts history pairs before the final unit read). The eventual CRT product therefore has exactly 16×4,044 classes mod 2^20·3^18. In a fixed class all the surviving lower thresholds hold for sufficiently large representatives.

The [144 / 1440 archive](https://github.com/eliottcassidy2000/math/blob/86a9b63926a52bf7da25a50d1d40278428cbaf0a/research/collatz-144-1440-0110-paired-backward-sharp-height-collar.md#the-144--1440-resolution-check) isolates the extra binary digit and factor 5. On this *combined test* the additional binary digit is already zero, while the mod-5 digit is entirely free: 5 is coprime to the survivor modulus. The possible t mod 9 are 3,4,6,7. Thus there are exactly four projected classes mod 144 and twenty mod 1440, five lifts per old class. Taking more precise readings of these two independent banks multiplies counts via CRT; it cannot use a terminal congruence to correlate them. To remove these classes one needs a constraint that actually couples the histories, or a stronger test on one side.

## Checked simultaneous witness

Use t=2685586432, so m=66000972178171 and p=132001944350881. The two reverse words in order away from the sources are

    221411112231112213     and     211322122111212222.

Successive inverse steps verify all 36 named predecessors in [m,7m) and prime to 3. The forward probes run for 33 and 34 steps; their minima are 66000972178171 and 74251093697371 and their largest tested odd sites are 356807684889125 and 451584726169121. This is a finite witness for both sides at one parameter, not a cycle witness.

## Replay of the banks

```js
function forward(d,K){
const D=1n<<BigInt(d),M=24576n*D;
let L=[];
for(let t=0n;t<D;t+=8n){
 const m=25339n+24576n*t;let ok=true;
 for(let [x,a] of [[m,M],[45217n+49152n*t,2n*M]]) {
  while(true){
   if(a<M||(a===M&&x<m)){ok=false;break;}
   if(a&1n)break;
   if((x&1n) &&(a>K*M||(a===K*M&&x>=K*m))){ok=false;break;}
   if(x&1n){x=(3n*x+1n)/2n;a=3n*a/2n;}
   else {x/=2n;a/=2n;}
  }
  if(!ok)break;
 }
 if(ok)L.push(Number(t));
}return L;
}
const A=forward(20,7n);
if (A.length!==16||A.some(x=>x%32))throw Error(A);
```

For the reverse side use the archived [paired inverse replay](https://github.com/eliottcassidy2000/math/blob/86a9b63926a52bf7da25a50d1d40278428cbaf0a/research/collatz-144-1440-0110-paired-backward-sharp-height-collar.md#exact-replay), change its exponent loop bound from 3 to 4, and call its existing recurrence as follows:
```js
const A=calc(18,7,1).A;
if(A.length!==4327||A.some(r=>r[1]!==8n*3n**17n||r[3]!==null))
  throw Error("inverse paths");
const U=new Set();
for(const [t,D,L,H,y,a,z,b] of A)
  for(let j=0n;j<3n;j++)
    if((y+a*j)%3n&&(z+b*j)%3n)U.add(t+D*j);
if(U.size!==4044||String([...new Set([...U].map(t=>Number(t%9n)))].sort())!=="3,4,6,7")
  throw Error("unit-filtered union");
```
