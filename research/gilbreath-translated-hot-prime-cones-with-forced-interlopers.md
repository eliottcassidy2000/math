# Actual translated hot cones with forced composite interlopers

Use the [bounded-gap cooling table](gilbreath-one-two-long-gaps-caps-sixteen-through-twenty.md) and the [staircase address distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). Here a translated cone means adding an integer to every entered prime, not advancing the left prime by one index in the same prime list. A hot cell is a half-gap triangle height at least two; the trace takes the leftmost height at each depth.

## Shortest first crossing

Take half-gaps (1,3) at starts **29** and **59**. The two prime triples are (29,31,37) and (59,61,67); both traces are (1,2), a first crossing at depth one. Width one cannot show a binary observation followed by a hot observation, so this is shortest in that sense. Both translations are in the common progression 29 modulo 30, which forces interlopers at offsets 4 and 6 to be divisible by 3 and 5 respectively; even integers are forced composite by parity.

## A delayed crossing on a single, minimal common wheel

Take half-gaps **(3,4,2,1,2,1,2,7)** and starts **83** and **1,954,343**, separated by 1,954,260 = 846·2310. The required offsets and trace are
```
required offsets: 0,6,14,18,20,24,26,30,44
left trace:       3,1,1,0,1,0,1,2
```
Thus the wall comes back above the binary cap at depth seven after six consecutive binary depths. Those six heights, and the height two at the delayed crossing, are identical on both actual blocks. The prime lists are (83,89,97,101,103,107,109,113,127) and (1954343,1954349,1954357,1954361,1954363,1954367,1954369,1954373,1954387). For the odd interior positions, a common divisor certificate is:

| Divisor | Offsets |
|---:|---|
| 3 | 4,10,16,22,28,34,40 |
| 5 | 2,12,32,42 |
| 7 | 8,36 |
| 11 | 38 |

Hence every start congruent to 83 modulo **2310** forces all these interlopers composite. This is the smallest even common wheel dividing the translation and using a proper divisor per odd interloper: for offsets 4,2,8,38, the gcd of the first translated value with the separation is respectively 3,5,7,11. Trial division shows the second start is the first later start in this wheel with the required primes.

There is also a deeper exact pair under cap 18 and two exceptions: starts 21,139 and 264,739, with half-gaps (2,3,4,3,3,5,4,2,1,9). Their trace is (2,1,0,0,1,1,1,0,1,3). They return to heat at depth nine after eight binary depths. This shift cannot use one common divisor per interloper, since at offset 12 the two composite values have gcd one (their displayed proper divisors in the replay are 13 and 43). Separate divisor residues for the two windows still force all interlopers.

## Fixed displacement under a prime-tuple conjecture

For either delayed example, put O for the required offsets and D for its fixed displacement. Use the residue of the first start modulo the product of the chosen interloper divisors (including 2); use the divisors for both windows if they differ. The linear forms for O ∪ (O+D) are admissible in this progression. For wheel primes the forms remain nonzero because the exhibited prime values exceed those primes; for any prime not dividing the wheel sample all starting classes. If p is at most the number of forms, the exhibited required primes are all larger than p and give an allowed class; larger p cannot be covered. Thus Dickson's conjecture would imply infinitely many consecutive-prime pairs with this *same* displacement and marked trace. The displayed concrete pairs require no conjecture.

## Exact replay

```js
function prime(n){if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true;}
function proper(n){for(let k=2;k*k<=n;k++)if(n%k===0)return k;throw Error(n);}
function gcd(a,b){while(b){const t=a%b;a=b;b=t;}return a;}
for(const [x,y,h] of [
 [29,59,[1,3]],
 [83,1954343,[3,4,2,1,2,1,2,7]],
 [21139,264739,[2,3,4,3,3,5,4,2,1,9]]
]){
 const O=[0];for(const z of h)O.push(O.at(-1)+2*z);
 const divisors=[];
 for(let d=0;d<=O.at(-1);d++)
   if(O.includes(d)){if(!prime(x+d)||!prime(y+d))throw Error(d);}
   else divisors.push([d,proper(x+d),proper(y+d),gcd(x+d,y-x)]);
 let a=h.slice(),trace=[];
 while(a.length){trace.push(a[0]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 console.log(x,y,O,trace,divisors);
}
```
