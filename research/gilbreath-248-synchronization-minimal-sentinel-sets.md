# Two certified sentinels suffice for the 248-gap edge reset

Start with the [twelve-stage register and genuine +62 to +68 segment](https://github.com/eliottcassidy2000/math/blob/cd504cf0916937946d54c60a4113a17377f2a162/research/gilbreath-248-edge-synchronization.md). Its base word at depth 172 is (2,2,0,0,0,2,2). Instead of assuming all four of its height-twos are already certified, give each uncertified two the enlarged alphabet {0,2,4}; keep the old zero positions on {0,4}. All comparisons receive the same word. This is a stronger robustness test, not a statement that a true prime height can be replaced independently.

**Exact result.** The inclusion-minimal sets of physical positions that must be certified as two to guarantee equality of *all twelve full edges* by +68 are
```
{+62,+68}   and   {+63,+67,+68}.
```
Thus +68 is indispensable in this model. +62 is the cheapest companion, but it can be traded for two other physical checks. Even when all four twos are certified, no earlier endpoint works uniformly. For the two-mark certificate the 72 admitted words synchronize at +66, +67 and +68 with multiplicities 48, 16 and 8, respectively. For the three-mark alternative all 24 first synchronize at +68.

The finite proof exhausts just sixteen certificates. For each candidate it enumerates the full allowed continuation and tests the entire right-edge vectors, not just their current apexes. Equality then persists under any future common continuation. A common negative witness for *every* certificate omitting +68 is (2,2,0,0,0,2,0); it agrees with the strongest such certificate on all its named twos. The replay also returns the exact distribution of synchronization times. See the earlier [ordered-seam comparison](https://github.com/eliottcassidy2000/math/blob/bcf6341138c85319756bad96c044a6abbed2d718/research/gilbreath_248_guard_one_shared_parity_read_survives_slide.md): it prices a carry *before* a slide, whereas this prices the smallest set of certificates that makes the entire old register dispensable *after* a continuation.

```js
const E=[];
for(const H of [0,4,8])for(const u of [0,1])for(const v of [0,1])
 E.push([4*v,4*(u^v),2,2,2,0,2,0,0,0,2,2,0,2,2,0,2,2,H]);
const row=[2,2,0,0,0,2,2], marks=[0,1,5,6];
function step(e,x){const a=[x];for(const z of e)a.push(Math.abs(a.at(-1)-z));return a;}
const all=[];
for(let m=0;m<16;m++){
 const fixed=marks.filter((_,i)=>(m>>i)&1), out={};
 function visit(Q,i,t){
  if(i===7){const k=t??"never";out[k]=(out[k]??0)+1;return;}
  for(const x of fixed.includes(i)?[2]:row[i]===2?[0,2,4]:[0,4]){
   const R=Q.map(e=>step(e,x));
   visit(R,i+1,t??(new Set(R.map(e=>e.join())).size===1?62+i:null));
  }
 }
 visit(E,0,null);all.push(out);
}
const good=all.flatMap((d,i)=>d.never?[]:[i]);
if(good.join()!=="9,11,13,14,15")throw Error(good);
if(JSON.stringify(all[9])!=='{"66":48,"67":16,"68":8}'||
 JSON.stringify(all[14])!=='{"68":24}'||!all[15][68])throw Error("times");
```

This is an exact local reduction in what needs checking. To extend it to the prime wall, the physical alphabet limits themselves still need a proof; they were supplied here.
