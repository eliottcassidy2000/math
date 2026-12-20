# Cap six: every prime cone cools to height two by depth 51

Any block of 53 consecutive odd primes, all full gaps at most 12, has half-gap apex at most 2 at depth 51. This applies to every address, without an Euler or parity filter. The previous [height-four cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md) stopped the search at height 3; retaining **every** height-3-or-higher parent and sieving up through 43 closes the next level. This does not exclude height 2 or imply Gilbreath's leading wall.

Start at depth zero with one half-gap in {3,4,5,6}. If the apex of a longer word is >=3, at least one of its overlapping one-shorter subwords has apex >=3, because parent entries are nonnegative. Neither occurrence nor uniqueness is needed for the enumeration; existence is enough. Prefix or suffix removal preserves wheel admissibility up to translation. Thus the following induction exhausts every possibility. Half-gap offsets have the same coverage as full offsets modulo each odd prime, since multiplication by 2 is invertible. For starts above 43, every word of actual primes passes the wheel. For starts at most 43, any block of 53 odd primes reaches the gap 113 to 127: even the earliest odd start 3 reaches it by the 30th odd prime. That gap exceeds the cap.

```js
const wheel=[3,5,7,11,13,17,19,23,29,31,37,41,43];
const expected=[8,24,50,106,182,350,616,964,1196,1700,2184,2970,
  3576,4592,5434,6176,5942,6610,7094,8884,7912,9188,8236,9504,
  6856,6778,5754,6338,5416,6696,5232,5016,4328,3694,2518,2312,
  1966,1908,1576,674,512,390,454,230,216,142,132,4,2,2,0];
function good(w){
  for(const p of wheel){
    if(p>w.length+1)break;
    let x=0, set=new Set([0]);
    for(const b of w){ x=(x+Number(b))%p; set.add(x); }
    if(set.size===p)return false;
  }
  return true;
}
function apex(w){
  const a=Array.from(w,Number);
  for(let k=a.length-1;k>0;k--)
    for(let i=0;i<k;i++)a[i]=Math.abs(a[i+1]-a[i]);
  return a[0];
}
let live=["3","4","5","6"];
for(let d=1;d<=51;d++){
  const next=new Set();
  for(const w of live)for(let b=1;b<=6;b++)for(const a of [b+w,w+b])
    if(apex(a)>=3 && good(a))next.add(a);
  if(next.size!==expected[d-1])throw Error("depth "+d);
  live=[...next];
  if(d>=48)console.log(d,live);
}
```

Independently an end-diagonal update computed the same counts: appending a gap to the right updates apices of the suffixes one at a time, and preserves the old left diagonal except for the newly created apex; prepending swaps the roles. At depth 50 the only survivors are the reflected words
```
512163212616323451654543233636163665436545165454323
323454561545634566361636332345456154323616212361215
```
Each has six extensions of height 3 before the depth-51 sieve, and each extension is rejected by at least one of 3, 5, 7, 13 or 17, as in the independent [terminal-guard replay](https://github.com/eliottcassidy2000/abstract-structures/blob/3bce7c0256fb7807251e5530739c69907a4d53a6/concepts/local-update-global-read/gilbreath-cap-six-height-three-sharp-guards-and-small-starts.md). Each depth-50 word is admissible at **all** primes: the same counts were obtained including 47 and 53 where applicable, and the 52 marked offsets cannot cover a prime >52. Thus 51 is sharp for admissible templates, not yet for actual consecutive primes. As usual, finitely many distinct CRT guards and a prime-tuples hypothesis would give a genuine consecutive occurrence; the present upper bound is unconditional.
