# The sharp 22-step Collatz Pell ray splits into two cooling lengths, neither terminal square

Use the [exhibited 14-odd square-chord plus sharp 22-step square-rival ray](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md), with its positive Pell exponents 2684+9216j. The main seed is n=2^14u−1, the square chord at the second cooling is c², and u=(4c²+5)/4848505. The ray does not have a single cooling length. **Even j gives exactly two halvings; odd j gives exactly three. Neither terminal odd landing is a square.** Both terminal landings are still above the seed. This concerns the displayed ray, not every phase or the eventual first drop.

The Pell coordinates are X=2048c and Y=9r for square rival r², with radicand D=14545515. Its stride ε^9216 is 1+2048√D mod 4096. The initial phase has X≡0 mod 4096 and Y odd. Since D is odd, one stride flips X/2048 mod 2 and leaves Y odd. On the other hand 3^14≡4848505≡9 mod 16, so
```
3^14u−1 ≡ 4(c²+1) (mod 16).
```
That is valuation 2 or 3 as indicated. Before the terminal odd landing the run only increased and then halved; even the third cooling height is above n because 3^14>8·2^14.

When the cooling length is two, the terminal height (3^14u−1)/4 is 2 mod 3. For the other half, the common Pell stride is 1 mod 11, and phase 2684 has X≡6 mod 11. Thus c≡3, 4848505≡2 and u≡4 mod 11. The third cooling terminal height (3^14u−1)/8 is then 6 mod 11, a nonsquare. This uses the exponent that already fixes both squares, rather than adding a separately chosen modulus phase.

```js
const D=14545515n,e=[62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626n,16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485n];
function mul([x,y],[a,b],m){return[(x*a+D*y*b)%m,(x*b+y*a)%m];}
function pow(n,m){let x=[1n,0n],a=e;while(n){if(n&1)x=mul(x,a,m);a=mul(a,a,m);n>>=1;}return x;}
const p=[791896980254742280n,207636708438013n];
for(const [m,W,P] of [[4096n,"1,2048","0,1565"],[11n,"1,0","6,8"]])
 if(String(pow(9216,m))!==W||String(mul(p,pow(2684,m),m))!==P)throw Error("phase");
if(3n**14n%16n!==9n||4848505n%16n!==9n||3n**14n%11n!==4n||4848505n%11n!==2n)
 throw Error("formula residues");
```
