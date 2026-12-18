# The span-65 cubic-moment partners must start at least 150 apart

The two [shortest admissible width-seven moment partners](https://github.com/eliottcassidy2000/abstract-structures/blob/0ba179908232e9306a0e0a45f38888f60a5b1b1f/abstract-concepts/gilbreath-cubic-moment-tied-joint-wheel-minimum-65.md) are now both realized by [actual consecutive primes in their stated orientation](https://github.com/eliottcassidy2000/math/blob/e33f8d1becf71f6bf8416aa365b67ebc67c70393/research/heraclitus-gilbreath-actual-width-seven-cubic-moment-collision.md). Their starts are far apart. For these exact shapes and with the full tape and moment collision retained, the least separation allowed by all prime wheels and by consistency of consecutive windows is **150 in ordinary prime units**. The same is true after reflecting both shapes. This is a necessary bound on actual occurrences above 13; attainment at that distance is conditional on prime tuples.

## Start alignment and overlaps

In half-offset units the shapes are U=(0,2,15,18,29,32,54,65) and V=(0,2,14,20,27,33,54,65). Let d be the half-offset separation with U first. The unique holes at primes 3 and 5 coincide for the two shapes; their shifts must therefore agree at both primes, giving d=0 mod 15. The wheel at 7 allows d mod 7 in {0,2,3,5,6}; wheels 11 and 13 impose no further restriction here. Larger primes cannot be covered by at most sixteen sites. Reversing the order negates the residue test, and reflecting both shapes swaps the corresponding two orderings.

There is no compatible overlap at d=0,15,30,45,60. Indeed a site marked in one window but inside the other must be marked in both. At d=75 the windows are disjoint and jointly admissible in either order. Prescribe each unmarked odd site within the two windows composite using its own auxiliary prime exceeding the entire span; that prime divides no marked difference from the unmarked site. CRT with those distinct primes preserves admissibility of the resulting sixteen linear forms. Dickson's conjecture then gives the desired pair of consecutive windows at this exact separation. This is not a claim that the known starts, or any unconditional starts, attain it.

Mixed orientations are a different question: reflected U followed by V is already compatible at half-distance 63, but the two moment triples and sign tapes no longer agree, so this does **not** lower the collision threshold.

## The two shapes have different prime-tuple weights

The exact singular-series ratio S(U)/S(V) is **161920/287469**. Doubling the offsets leaves the odd-prime occupancy factors unchanged and contributes identical parity factors. Since the two tuples have equal size, the ratio is the product of the omitted-residue count ratios. Only primes at most 65 can contribute, and the distinct factors occur at:
```
p       7 11 13 17 19 29 31 47
|U mod p|5  5  5  7  8  7  8  7
|V mod p|4  6  4  6  6  8  7  8
```
If the fixed-tuple Hardy–Littlewood asymptotics hold for each tuple and its one-site enlargements, this is also the limiting ratio of consecutive-window occurrences: those extra-site counts are a lower power of log X, and only finitely many intervening sites are possible for these fixed shapes.

## Replay

```js
const U=[0,2,15,18,29,32,54,65],V=[0,2,14,20,27,33,54,65];
const rev=A=>A.map(t=>65-t).reverse();
const size=(A,p)=>new Set(A.map(t=>t%p)).size;
function local(A,B,d){
 const C=B.map(t=>t+d);
 if(A.some(t=>t>=d&&t<=d+65&&!C.includes(t))
   ||C.some(t=>t<=65&&!A.includes(t)))return false;
 return [3,5,7,11,13].every(p=>size([...A,...C],p)<p);
}
for(const [A,B] of [[U,V],[V,U],[rev(U),rev(V)],[rev(V),rev(U)]])
 if(Array.from({length:76},(_,d)=>d).find(d=>local(A,B,d))!==75)throw Error("threshold");
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
let u=1n,v=1n;
for(let p=3;p<=65;p++)if(prime(p)&&size(U,p)!==size(V,p)){
 u*=BigInt(p-size(U,p));v*=BigInt(p-size(V,p));
}
if(u*287469n!==v*161920n)throw Error("ratio");
```

The source distinction is between equal moments plus signs, compatible positional overlap, and the singular series. The first does not imply the second or the third. For comparison the [strict span-150 partners](https://github.com/eliottcassidy2000/math/blob/8593dbc7bf4abbc1d96d219020652bdb835e6256/research/weil-gilbreath-span-150-joint-prime-wheel-and-density.md) have a different minimum alignment and ratio; the strict actual-prime pair remains open.
