# A cap-eleven adjacency guard using no prime above 307

For the span-1826, 141-mark [cap-eleven equality tape](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js), the following CRT progression makes any simultaneous prime hit automatically consecutive. It improves the [311 guard](https://github.com/eliottcassidy2000/math/blob/a91a72aba5d678a5517f60f2c5851f4373c16794/research/hadamard-gilbreath-cap-eleven-adjacency-guard-311-and-wheel-139.md). No prime above 307 is used. The [existing obstruction through 271](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md) still applies; no minimality at 307 is claimed.

Each pair (p,a) means require the start N≡−a mod p, and require N odd. There are 62 odd guard primes. Every one of the 773 intervening unmarked even offsets lies in a guard class, and no selected mark lies in any of them.
```
[[3,1],[5,4],[7,1],[11,4],[13,9],[17,12],[19,10],[23,14],[29,15],[31,18],[37,7],[41,28],[43,24],[47,45],[53,40],[59,58],[61,2],[67,11],[71,12],[73,18],[79,69],[83,9],[89,36],[97,35],[101,55],[103,16],[107,60],[109,61],[113,48],[127,115],[131,28],[137,35],[139,38],[149,128],[151,30],[157,102],[163,10],[167,3],[173,72],[179,100],[181,40],[191,102],[193,75],[197,167],[199,190],[211,96],[223,59],[227,9],[229,133],[233,166],[239,103],[241,61],[251,44],[257,15],[263,240],[269,122],[271,32],[277,271],[281,274],[283,6],[293,214],[307,99]]
```
The residue and modulus are
```
N₀ = 189160834265535226296583745437257486118679265066041277980928127432990096011165600973016673652058053796799710160492110724971
M  = 627440385707582426053018125484090845262177494922473844946893937672054123806336803541937264773086545786776463753253544153470
```
Each guard p is smaller than every tested odd number when N>307, so an unselected even offset gives a proper divisor; unselected odd offsets are automatically even. The chosen classes avoid all marks. At each unassigned prime the CRT progression is invertible and the original offsets are admissible (in particular every unassigned prime exceeds 307>141). Thus Dickson's conjecture implies infinitely many simultaneous prime hits within this progression, though neither the certificate nor that conjecture specifies the first one. The same certificate works in reflection via a↦1826−a modulo p.

An independent verifier needs only the offset array z in the pinned source:
```js
const guard=[[3,1],[5,4],[7,1],[11,4],[13,9],[17,12],[19,10],[23,14],[29,15],[31,18],[37,7],[41,28],[43,24],[47,45],[53,40],[59,58],[61,2],[67,11],[71,12],[73,18],[79,69],[83,9],[89,36],[97,35],[101,55],[103,16],[107,60],[109,61],[113,48],[127,115],[131,28],[137,35],[139,38],[149,128],[151,30],[157,102],[163,10],[167,3],[173,72],[179,100],[181,40],[191,102],[193,75],[197,167],[199,190],[211,96],[223,59],[227,9],[229,133],[233,166],[239,103],[241,61],[251,44],[257,15],[263,240],[269,122],[271,32],[277,271],[281,274],[283,6],[293,214],[307,99]];
const Z=new Set(z), holes=Array.from({length:912},(_,i)=>2*i+2).filter(h=>!Z.has(h));
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
if(z.length!==141||z.at(-1)!==1826||holes.length!==773)throw Error("carrier");
if(new Set(guard.map(([p])=>p)).size!==guard.length||
  guard.some(([p,a])=>!prime(p)||p>307||z.some(x=>x%p===a)))throw Error("bad guard");
if(holes.some(x=>!guard.some(([p,a])=>x%p===a)))throw Error("uncovered");
const n=189160834265535226296583745437257486118679265066041277980928127432990096011165600973016673652058053796799710160492110724971n, m=627440385707582426053018125484090845262177494922473844946893937672054123806336803541937264773086545786776463753253544153470n;
if(n%2n!==1n||n<0n||n>=m||m!==guard.reduce((M,[p])=>M*BigInt(p),2n)||
  guard.some(([p,a])=>(n+BigInt(a))%BigInt(p)!==0n))throw Error("CRT");
```
The guard was found by replacing one allowed residue at a time to cover a currently uncovered named hole; every phase is independently checked above. A search result that leaves holes is not an impossibility result for a smaller cutoff. This is a new sufficient adjacency guard, not a height exclusion or an actual consecutive-prime example.
