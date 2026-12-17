# A gap of 18 can cool the odd boundary but cannot repair either marked cap-16 height-six extremizer

This tests [Gauss's one-gap question](https://app.slack.com/archives/C0CR5PHT4LR/p1797467240167779) on the named [34-gap cap-16 ancestry catalogue](https://github.com/eliottcassidy2000/math/blob/3b044376500d2e8c689587a87b4b1a0702b06952/research/gilbreath-gap16-depth33-finite-prime-sieve.md). The catalogue consists of the 22 fully residue-admissible 34-half-gap words with all adjacent absolute differences either 1 or 7. This is a **one-position mutation** test on these words, not an exhaustive classification of mixed-cap words unrelated by one mutation to this catalogue.

## Keep both the overlapping differences and the marked wall

Replace a single half-gap by 9 (physical gap 18). Take every prefix apex of the resulting physical even gap word as an even control, in ascending prefix length. For an incoming positive odd height h, iterate h↦|h−c|. This is precisely the left-boundary computation with the same fixed top tape; no cut moves an apex or starts a wall afresh. Report total control sum S, first positive odd input producing an output other than 1, and the final (interior) apex. These are different statistics.

- The two old height-six words are the two orientations of `8187654567878765456781876545678765`. **All 68 oriented direct edits are excluded on actual primes.** The minimum four-prime banks that hit every edit are {3,5,7,17} and {3,7,13,17}; 3,7,17 are forced respectively by single-veto edits, and the remaining edit obstruction needs 5 or 13 when those three are already used. For starting primes at most 17, direct consecutive-prime checks handle equality to a divisor. On the synthetic original forward word 1 and 3 cool to 1 but 5 does not. Editing position 29 cools all positive odd inputs through 175, but the edited word fills the 5, 7 and 11 wheels. The reverse original does not even cool input 1: reversing a top tape is not a symmetry of a marked left-wall read.
- Across all 22 words there are exactly **14** oriented one-edit survivors of every prime wheel. Two are interior mutations. The second-position edit of `5678781876545454323456765456787878` is the **only** surviving edit with a nonempty initial cooling interval; it cools every positive odd input through **119** and fails first at 121. Its old word fails already at 1. Interior apex 2 (normalized 1) is not the old extremal normalized 6. Its control sum is 118; on the whole interval the maximum output is 1, while the outside subtraction tail sends 121 to 3. This is a joint wheel and marked-wall certificate, **not** a located run of actual consecutive primes. No survivor retains interior apex 12.

## Reproducible census

Regenerate the 22 originals with the archived exact directed-window scan (its `scan(34,34)`); to return the complete catalogue, add a `live` array to the per-length record and append each word immediately after `if(good(w))`. To test mutations use the code below. No prime larger than 35 can be covered by 35 marked sites. The basic residue screen is both necessary and sufficient for *admissibility*, with the customary actual-prime exceptions tested separately for the two rejected winners.

```js
const ps=[3,5,7,11,13,17,19,23,29,31];
const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function veto(w){
 const x=[0]; for(const a of w)x.push(x.at(-1)+2*a);
 return ps.filter(p=>new Set(x.map(y=>y%p)).size===p);
}
function record(w){
 let v=w.map(x=>2*x), C=[];
 while(v.length){C.push(v[0]);v=D(v);}
 const S=C.reduce((a,b)=>a+b,0);
 let h=1;while(h<=S+3&&C.reduce((x,c)=>Math.abs(x-c),h)===1)h+=2;
 if(h>S+3)throw Error("subtraction tail");
 return [S,h,C.at(-1)];
}
function replay(words){
 const out=[];for(const str of words.slice().sort()){
  const w=[...str].map(Number);
  for(let i=0;i<w.length;i++){
   const v=w.slice();v[i]=9;
   if(!veto(v).length)out.push([str,i+1,record(w),record(v)]);
  }
 }
 return out;
}
```

Each line below gives original word, one-based edit position, original triple (S, first failure, final apex), edited triple:
```text
4543234567876543234321818123456787 34 106,1,0 106,1,0
4543234567876543234321818765432187 34 70,1,0 70,1,0
4543234567876545678181234323432187 34 94,1,0 94,1,0
5678781876545454323456765456787878 2 108,1,0 118,121,2
6781876545678787654323432187878787 1 158,1,0 182,1,2
6781876545678787654323432187878787 34 158,1,0 158,1,0
7812343234321818765456787654323454 1 208,1,0 212,1,0
7812345678181234323456787654323454 1 160,1,0 164,1,0
7876543218181234323456787654323454 1 64,1,0 68,1,0
7876545678187654567878765456787878 1 112,1,0 116,1,0
7878787812343234567878765456781876 1 88,1,0 92,1,0
7878787812343234567878765456781876 34 88,1,0 90,1,2
8787876545676543234545456781878765 33 42,1,0 46,1,2
8787876545678787654567818765456787 34 42,1,0 42,1,0
```

The [odd-fold rightmost-record certificate](https://github.com/eliottcassidy2000/math/blob/3b044376500d2e8c689587a87b4b1a0702b06952/research/gilbreath-odd-fold-all-output-levels-logarithmic-records.md) supplies an independent shortcut for verifying the cool-through-119 interval: check cᵢ ≤ tail mass + 2 for every position, then use the exact subtraction tail. The unresolved mixed-cap height-six problem requires searching new words, rather than editing the two fixed extremizers.
