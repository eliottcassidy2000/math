# Prime 127 is the exact cutoff for the sharp-gap eight-site CRT bank

For the [cap-122 placement](https://github.com/eliottcassidy2000/math/blob/977aefaa88ee895f418d2b9b3852905a9b2af41f/research/gilbreath-induced-eight-cycle-sharp-gap-cap-122.md), the marked half-slots are `0,6,24,48,109,145,175,181` up to reflection. [The exact cardinality result](https://github.com/eliottcassidy2000/math/blob/8208b3cd52cc409abc3623c9045b78bb965f69f9/research/gilbreath-sharp-eight-cycle-exact-27-crt-guards.md) excludes 26 extra primes after 3,5,7 in both phases. I now get the strongest possible bound on the actual primes used:

* The minimum largest guard is **127**. The 27 additional guards can be **every prime from 11 through 127**, with no omissions.
* The minimum odd guard product is **127#/2**. It is minimal even when allowing more than 27 guards, since any such bank still uses at least 27 distinct primes above 7. Including the parity condition gives the minimum CRT modulus **127#**.
* The finite bank below uses hole 2 at all of 3,5,7. Its representative odd start is `721804463461336525915315617329345755504591624391` modulo `4014476939333036189094441199026045136645885247730`.

The prime cap and modulus lower bounds follow just by ordering distinct primes once the cardinality lower bound is supplied. It is the existence of a simultaneous assignment on this forced smallest prime set that needed a new check. The original 27-prime witness reached 193. The new bank came from the promotion/rainbow search with a finite prime bank: after reserving a different prime for each pair, match unmatched singletons to actual unused legal primes, rather than accepting arbitrary fresh singleton primes. This is the [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction between independent legality and simultaneous use of named resources. A separate [cap-144 cutoff calculation](https://github.com/eliottcassidy2000/math/blob/ff311eda914c6b01252886ff5ec057add9986fbc/research/gilbreath-cap144-42-guard-cutoff-and-crt-modulus-reduction.md) illustrates why a small prime bank need not follow from minimum cardinality.

The number 127 also occurs as a [dyadic parity depth](https://github.com/eliottcassidy2000/math/blob/51af190cd81ffcb62a7d0910f55c461e1a6440d9/research/littlewood-gilbreath-dyadic-actual-prime-parity-run-census-1e9.md), but here it is the 31st prime, not a Rule 90 lag. Coincidence, not implication. The CRT calculation forces intervening compositeness once the start exceeds 127. It does **not** force the marked numbers to be prime or settle Gilbreath.

```js
const S=[0,6,24,48,109,145,175,181];
const B=[[11,1],[13,8],[17,3],[19,9],[23,15],[29,4],[31,13],[37,18],[41,10],[43,40],[47,19],[53,43],[59,31],[61,2],[67,36],[71,70],[73,8],[79,69],[83,25],[89,76],[97,39],[101,49],[103,15],[107,64],[109,94],[113,46],[127,115]];
const P=[];for(let p=2;p<=127;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
if(JSON.stringify(B.map(x=>x[0]))!==JSON.stringify(P.filter(x=>x>7)))throw Error("prime set");
const H=[[3,2],[5,2],[7,2],...B], covered=i=>H.some(([p,r])=>i%p===r);
for(let i=0;i<=181;i++)if(covered(i)===S.includes(i))throw Error("site "+i);
const a=721804463461336525915315617329345755504591624391n, M=4014476939333036189094441199026045136645885247730n;
if(P.reduce((t,p)=>t*BigInt(p),1n)!==M||a<0n||a>=M||a%2n!==1n||
 H.some(([p,r])=>(a+BigInt(2*r))%BigInt(p)))throw Error("CRT class");
```
