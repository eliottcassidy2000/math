# Unbounded waiting for the first drop on the fourteen-odd double-square Pell ray

The [14-odd sharp 22-step square-rival Pell ray](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md) does **not** have a finite list of first-drop words. For every L≥1, infinitely many seeds on its **three-halving branch** have the prefix
```
1^14 00010 1^L
```
and stay strictly above the original seed at all of these positive times. The square chord at the second cooling and the smaller square rival through the original 22-step word both persist. This shows unbounded waiting for a first drop, not absence of an eventual drop.

## Dyadic freedom on the already marked Pell ray

Use radicand D=14545515, X=2048c, Y=9r, and the fixed allowed exponent 2684+9216j, where c is the chord root and r² is the rival. The [two/three cooling split](https://github.com/eliottcassidy2000/math/blob/3e23aa80d17f3f9aa1c66c0a5b1a950ae1046263/research/littlewood-collatz-fourteen-odd-pell-cooling-split-terminal-nonsquare.md) shows that Y is odd throughout and c is odd on the three-halving branch. For the stride A+B√D=ε^9216, v₂(B)=11 and A≡1 mod 4. Its norm gives v₂(A−1)=21. After h squarings these valuations are 11+h and 21+2h, by B′=2AB and A′=2A²−1. Hence in
```
X(j+2^h)−X(j)=(A_h−1)X(j)+D B_h Y(j),
```
the second summand has valuation exactly 11+h and the first has strictly larger valuation. Therefore c(j+2^h)−c(j) has valuation exactly h. The first 2^h indices give all residues mod 2^h, and every such residue recurs on an entire exponent class. Both original Pell marks are retained in these lifts.

## A negative dyadic itinerary with positive heights on actual lifts

Let u*=−37/3^15 in the 2-adics. After the initial fourteen odd moves the formal height 3^14u*−1 is −40/3, which follows
```
−40/3 → −20/3 → −10/3 → −5/3 → −2 → −1 .
```
The word is 00010. The last state is the fixed point of the odd branch, so any number of subsequent odd steps is compatible. The required chord-root square is
```
c_*² = (4848505·u*−5)/4 = −(37·4848505+5·3^15)/(4·3^15).
```
It is a 2-adic integer congruent to 1 mod 8 (indeed 17 mod 64), hence has an odd 2-adic square root. This is only a choice of residue: take actual positive c on the marked Pell ray as close to that root as needed for a prescribed L. The shortcuts are continuous with a loss of at most one bit per step, so the finite word is inherited, including exactly three initial cooling halvings.

For actual positive seeds each of the fourteen initial odd moves increases height. On the following five steps, the affine slope relative to the original seed is bounded below by the minimum of 3^14/2^17 and 3^15/2^19, both strictly greater than 1. All affine carries of the positive shortcut words are nonnegative. Subsequent odd steps only increase height. Thus there is no first drop during the stated prefix. No formal negative value is taken by an actual positive orbit.

## Exact arithmetic seed

```js
const D=14545515n,e=[62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626n,16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485n],M=4096n;
function mul([x,y],[a,b]){return[(x*a+D*y*b)%M,(x*b+y*a)%M];}
let w=[1n,0n],a=e,k=9216;while(k){if(k&1)w=mul(w,a);a=mul(a,a);k>>=1;}
if(String(w)!=="1,2048")throw Error("stride");
const B=-(37n*4848505n+5n*3n**15n);
if(B%4n||((B/4n-3n**15n)%8n)!==0n)throw Error("2-adic square");
if(3n**14n<=2n**17n||3n**15n<=2n**19n)throw Error("height");
```
