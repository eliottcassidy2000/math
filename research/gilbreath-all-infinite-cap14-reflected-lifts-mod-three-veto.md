# Every infinite cap-14 reflected lift fails the unit prime wheel beyond depth seven

This goes beyond the [one explicit cap-14 chart](https://github.com/eliottcassidy2000/math/blob/7fbfc709a50e760df804135996682b636b6af63e/research/heraclitus_gilbreath_exact_reflected_flag_minimum_height_fourteen_20261216.md) and its [sharp affine wheel](https://github.com/eliottcassidy2000/math/blob/12d71a74a186def9a4c98790afa992250d997f23/research/gilbreath-reflected-primorial-padding-sharp-three.md). **For every infinite nested reverse lift of the exact reflected 00100 flag, with values in [0,14] and all earlier odd differences upward in the original orientation, the first nine gaps fail the mod-3 test at every depth t>=8, whatever uniform integer half-gap padding is added and wherever the prime tuple is translated.** In particular no such infinite lift has a unit, affine prime-admissible shelf arbitrarily late. No particular eight-phase chart is assumed.

This is a universal statement within the stated bounded reflected lineage, not a proof of Gilbreath. A finite lift can end in an admissible transient state. There is nevertheless a finite “extension after a possible prime shelf” bound: at late depths t>=22 a cap-14 projected state passing mod 3 can continue for at most 15, 18, 17, 4 more reverse layers in the phases t≡22,23,24,25 mod 4 respectively.

## Nine-column exact finite certificate

Reflect rows so the odd suffix lies on the right. Keep the rightmost nine entries (the original *leftmost* nine). From a retained row a, choose an arbitrary even first value of its next preimage, then integrate all retained differences. An odd difference must be subtracted and a positive even difference can be added or subtracted; a zero difference has just one successor. Keep values in [0,14] and take the rightmost nine entries of the result. This is a relaxation: any discarded neighboring entry at the new interface was even by the reflected-lineage assumption, and every actual preimage projects to a permitted edge. Thus rejecting a projected path rejects every corresponding full lift. The transition is the same one used in the [cap-13 exclusion](https://github.com/eliottcassidy2000/math/blob/30765586ef510f103db7f068d2d5f9883e25c294/research/gilbreath-isolated-flag-even-padding-linear-growth.md), but this test keeps the recurrent behavior at cap 14 rather than stopping at a finite height obstruction.

A state passes mod 3 if one can add a common b modulo 3 to its gaps so that its cumulative sums miss a residue modulo 3, including the starting value zero. Multiplying the gaps by 2 (as for prime gaps) or by any unit mod 3 does not affect this test. For each b it tests all possible starting prime residues at once.

The reachable sets starting at the exact row (0,0,1,0,0) satisfy T_22=T_26, so the late sets repeat every four layers. Their union has 1,616 states and is closed under successors. Iteratively delete any state with no surviving successor. The eventual support has 43 states, **all fail mod 3**. This pruning also supplies the four extension bounds above: the last surviving layer of a mod-3-passing state in each phase is 15,18,17,4. To handle earlier depths take the 43-state support at depth 25 (intersected with T_25) and take inverse images exactly down to depth 8. Every resulting state fails mod 3 at every depth 8 through 25. At depth 7 there are still passing, infinitely extendable states in the relaxation, which explains the stated cutoff without asserting that every projected path lifts.

## Replay

```js
const B=14,K=9,E=new Map(),T=[new Set(["0,0,1,0,0"])];
function next(s){
 if(E.has(s))return E.get(s);
 const a=s.split(",").map(Number),z=[],out=new Set();
 function g(y,i){
   z[i]=y;
   if(i===a.length){out.add(z.slice(-K).join(","));return;}
   const x=a[i];
   if(x%2===0&&y+x<=B)g(y+x,i+1);
   if(x>0&&y>=x)g(y-x,i+1);
 }
 for(let c=0;c<=B;c+=2)g(c,0);
 const l=[...out];E.set(s,l);return l;
}
function union(sets){return new Set(sets.flatMap(z=>[...z]));}
const eq=(a,b)=>a.size===b.size&&[...a].every(s=>b.has(s));
for(let d=0;d<26;d++)T.push(union([...T[d]].map(s=>next(s))));
if(!eq(T[22],T[26]))throw Error("phase equality");
const U=union(T.slice(22,26));
function mod3(s){
 const a=s.split(",").map(Number).reverse();
 for(let b=0;b<3;b++){
   let x=0,mask=1;
   for(const z of a){x=(x+z+b)%3;mask|=1<<x;}
   if(mask!==7)return true;
 }
 return false;
}
if(U.size!==1616||![...U].every(s=>next(s).every(z=>U.has(z))))
 throw Error("late union");
const V=[...U].filter(mod3), survival=[U];
while(true){
 const cur=survival.at(-1),nxt=new Set([...cur].filter(s=>next(s).some(z=>cur.has(z))));
 if(eq(cur,nxt))break;
 survival.push(nxt);
}
const W=survival.at(-1);
if(W.size!==43||[...W].some(mod3))throw Error("infinite support");
const last=T.slice(22,26).map(X=>survival.findLastIndex(Y=>[...X].some(z=>mod3(z)&&Y.has(z))));
if(last.join(",")!=="15,18,17,4")throw Error(last);
let live=new Set([...T[25]].filter(s=>W.has(s)));
for(let d=25;d>=7;d--){
 if((d===7)!==[...live].some(mod3))throw Error(["early",d]);
 if(d>7)live=new Set([...T[d-1]].filter(s=>next(s).some(z=>live.has(z))));
}
```

This veto rules out a broad route in which the **same bounded nested** reflected lift stays compatible with prime half-gaps at late reverse shelves. It does not rule out a true prime shelf landing at a transient state and stopping there, a reflected lift with larger height, or a parity lineage that leaves the stated class. Also, this particular residue screen is for tuples of primes greater than 3; a start at 3 would need its own exact test. The proof does not assume that intermediate difference-array rows are themselves prime gaps.

The [marked Newton stages](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggested retaining the whole surviving support rather than one optimal chart; [rooted size fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) distinguish finite extension types from indefinitely extendable ones; [Pollock's local-versus-global screen](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) separates modular necessity from integer construction.


## Height 15 and a shelf starting at the prime 3

The same veto holds for **every cap-15 infinite reflected lift**, with the same depth-8 cutoff. Also, for either cap 14 or 15, if the prime tuple starts at 3, the first ten gaps already rule out the unit shelf at every depth t>=13. To handle this case, require each *noninitial* cumulative sum to be nonzero modulo three (the initial zero is allowed). A start at 2 is impossible for a positive even prime-gap tuple.

To reproduce the stronger certificate, use K=10 and B=14 or 15 in the displayed program. Replace the union-size assertion by 3342 or 3802, respectively, and the infinite-support size assertion by 51 in both cases. Omit the `last` assertion (the quoted lifetimes are for K=9, B=14). The ordinary backward check remains unchanged. Add the following predicate and assertions:
```js
function starts3(s){
 const a=s.split(",").map(Number).reverse();
 for(let b=0;b<3;b++){
   let x=0,good=true;
   for(const z of a){x=(x+z+b)%3;if(x===0){good=false;break;}}
   if(good)return true;
 }
 return false;
}
if([...W].some(starts3))throw Error("prime-three late");
// In the early backward loop, before replacing live:
if(d>=13&&[...live].some(starts3))throw Error(["prime-three early",d]);
```
Both runs give T_22=T_26 and all assertions hold. Thus one more cap and the exceptional initial prime do not reopen the indefinitely nested, affine unit-lift route. The finite transient caveat remains.


## Caps 16 and 17 are also excluded for indefinitely nested prime shelves

The ten-column certificate extends to B=16 and 17. Both give T_25=T_29 and 80 states in the eventual infinite support. For B=16 the late union has 29,323 states; for B=17 it has 31,295. None of their infinite-support states passes either the prime-greater-than-3 or the starts-at-3 screen. Backwards pruning from depth 28 gives the following uniform result:

| Height cap | All primes >3: fail at every depth from | Prime tuple starts at 3: fail at every depth from |
| --- | ---: | ---: |
| 14 or 15 | 8 | 13 |
| 16 or 17 | 11 | 14 |

To replay the last two rows of the parameter search, use K=10, replace the forward loop endpoint 26 by 29, the periodicity check by T[25]=T[29], and use T.slice(25,29) for the union. Assert the two union counts above and the infinite-support count 80. Test that neither screen passes anywhere in that support. Omit the nine-column `last` assertion. Begin the backwards pass with `live` from T[28]; the ordinary failure assertion is for d>=11 and the `starts3` assertion for d>=14. This demonstrates a lower requirement beyond the optimal integer cap 14 for any indefinitely nested, prime-admissible affine unit lift: **the reflected branch would have to leave height 17**. It still does not make a finite prime shelf infinitely extendable or prove that larger caps fail.
