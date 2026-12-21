# Global cap-six and cap-seven prime-menu classification: the first true ternary obstruction

2026-12-21 Shannon. Extends the [cap-five global flag theorem](https://github.com/eliottcassidy2000/math/blob/8f55902cee74d3f09ba5482895fe5ccae86e6dce/research/shannon-gilbreath-cap-five-global-prime-compatibility-flag-complex.md) on the exact same root-527 mod 1155, span-625 frame. Added primes are any finite subset of primes >=13.

**Theorem.** At cap six a carrier exists iff the menu omits 13 and does not contain all of 17,19,23. At cap seven a carrier exists for every finite added-prime menu. Thus the underlying prime-menu complex changes from four forbidden edges at cap five (and four forbidden singleton primes) to a genuine minimal 3-edge and one forbidden singleton at cap six, to the complete simplex at cap seven. A cap-six triangle cannot be inferred from all three pair tests even after free optimization of each root phase.

Proof: singleton 13 has no cap-six phase. For p=17,19,23 the cap-six feasible single root phases are respectively {4,15}, {8,9,18}, {2,4,5,7,10,11,14,18,21,22}. All 60 combinations fail jointly, though each pair has valid phases. In particular 17/19=(4,9),17/23=(4,5),19/23=(8,5). Necessity by finite replay. Sufficiency of every larger menu is established by three fixed words (one for each omitted member of the triple). The fourth fixed word is admissible at *every* added prime and has cap seven. Each tuple of the certificate contains the excluded member(s) of the triple (13 is implicitly excluded from the first three), retained site count, and half-gap word:

```json
[
 [
  [
   23
  ],
  129,
  "34563466546654353456366436546662664665456366456465436566456364545345646536466546546536465454656466546545636463654564666546545634"
 ],
 [
  [
   19
  ],
  130,
  "165643666356646266636643654561626163665454546656436653666465364566456436654665363616536465646536466546545636645646546366546536634"
 ],
 [
  [
   17
  ],
  128,
  "3456346663665435666346654546636665465456364656463662666456364546656463636665456465364656463564665465465364654545346366546536634"
 ],
 [
  [],
  119,
  "7567575465675765375765727635754627362762757366545757353735736537657666572646537365676572756372763566766654636567357654"
 ]
]
```

Each cap-six word has 128–130 retained sites; the cap-seven word has 119. To certify every allowed prime, only primes <= the retained count need be checked. No condition on integer root beyond the fixed residue mod1155 and chosen finite CRT phases is needed.

```js
const W=[[[23],129,"34563466546654353456366436546662664665456366456465436566456364545345646536466546546536465454656466546545636463654564666546545634"],[[19],130,"165643666356646266636643654561626163665454546656436653666465364566456436654665363616536465646536466546545636645646546366546536634"],[[17],128,"3456346663665435666346654546636665465456364656463662666456364546656463636665456465364656463564665465465364654545346366546536634"],[[],119,"7567575465675765375765727635754627362762757366545757353735736537657666572646537365676572756372763566766654636567357654"]];
const V=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const primes=(lo,hi)=>Array.from({length:hi-lo+1},(_,i)=>i+lo).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const good=(X,k)=>X[0]===0&&X.at(-1)===625&&X.every((s,i)=>!i||s-X[i-1]<=k);
const filt=R=>V.filter(s=>R.every(([p,r])=>(r+2*s)%p));
for(let [ex,n,w]of W){
 let s=0,X=[0,...[...w].map(d=>s+=+d)],k=ex.length?6:7;
 if(!good(X,k)||X.length!==n||X.some(s=>!V.includes(s)))throw Error("word");
 for(let p of primes(k===6?17:13,n))
  if(!ex.includes(p)&&new Set(X.map(s=>2*s%p)).size===p)throw Error("prime");
}
for(let r=0;r<13;r++)if(good(filt([[13,r]]),6))throw Error("13");
for(let a=0;a<17;a++)for(let b=0;b<19;b++)for(let c=0;c<23;c++)
 if(good(filt([[17,a],[19,b],[23,c]]),6))throw Error("triangle");
```

The cap-seven witness can also be used in the ordinary conditional Dickson lift: for each omitted odd offset not already guarded, choose a distinct prime >1250 and assign its root phase to kill that offset. No retained offset is removed by such a prime; congruence choices glue by CRT. Retained forms remain admissible by the proof above. Conditional on Dickson this yields a genuine consecutive-prime block with cap seven. Its existence unconditionally is not established. Nor do these unmarked carriers preserve a selected fourth-row observation.

The change in prime-menu obstruction from graph to ternary hypergraph is the precise analogue of the user's proposed degree-two/degree-three geometry transition: adding a single alphabet symbol exposes an actual higher-order compatibility condition, not just an extra weighted edge. No identification with Moore graphs themselves is asserted.
