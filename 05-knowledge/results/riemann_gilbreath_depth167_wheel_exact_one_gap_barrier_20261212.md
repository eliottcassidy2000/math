# The depth-167 Gilbreath wheel escapes over exactly one extra gap

Take [Euler's reference wheel at depth 167 with prime 277 deleted](https://github.com/eliottcassidy2000/math/commit/49857569c24920bbfd2a376ad4fd9a71f72b1e4e). The starting gaps are 483 and 760 (half-offsets). Its 320-state plateau has no exit staying at two or fewer gaps. **Allowing three gaps is sufficient.** The sequence below uses 50 single-prime phase changes, never leaves more than three gaps, and finishes with the unique uncovered gap 735. The endpoint differs at 20 primes from the reference. The 50 moves are an upper bound on length, not a shortest-path assertion.

This settles two different optimization problems. First, the minimum peak uncovered count on a path from this particular reference wheel to a better wheel is **three**, by the exhaustive plateau lower bound and the literal upper route. Second, the global minimum uncovered count at cutoff 271 for this named word is **one**: the endpoint below witnesses one, and the independent [solver-free cutoff proof](https://github.com/eliottcassidy2000/math/commit/5f9e4b3e4149241aa2297e77b88c715a7cb6db1b) rules out zero. These complement, rather than change, the exact complete-wheel cutoff 277. Reflection of each phase along the word's span transfers the route to the reverse word.

### Discovery and verification

Remove the gaps covered by every assignment through forced primes. For a given prime, phases hitting exactly the same remaining set are interchangeable for gap cost. In particular a path on these coverage classes lifts by using one representative per phase change; a change between equivalent classes is unnecessary for finding a peak bound. I used weighted search restricted to at most three uncovered gaps, then shortened by replacing stretches with direct reorderings of their endpoint changes. The discovery path and optimizer are not proof obligations. The certificate below checks every step against the *original* full list of marked and unmarked offsets, so no modelling equivalence is needed to trust the upper bound.

Three outside prompts: [hypercube edge-multiset annealing](https://github.com/eliottcassidy2000/math/commit/12d7b60c8d13f8f85f2ca55ae239a4c0780b2f16) suggested separating approximate search from literal verification; [deterministic sibling charts](https://github.com/eliottcassidy2000/math/commit/91977be0fefd534b139de0811f584091ba402c20) suggested keeping a fixed hidden core and treating each new dial as a single intervention; [denominator erasure](https://github.com/eliottcassidy2000/math/commit/e92b4f3771b6091cc6bac5ff4fec19de3f9efd17) is a warning that a summary read can hide distinctions. Here the gap count is a cost, not the full phase state or a sufficient search key. None of these analogies gives an actual consecutive prime run.

### Replay (Node.js)

Pairs in the route mean (prime, new covered residue mod that prime).

```js
const word="169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198";
const ref=[[3,2],[5,4],[7,6],[11,6],[13,10],[17,8],[19,15],[23,9],[29,13],[31,9],[37,25],[41,17],[43,28],[47,3],[53,19],[59,58],[61,23],[67,58],[71,3],[73,38],[79,34],[83,58],[89,40],[97,55],[101,8],[103,52],[107,61],[109,31],[113,45],[127,81],[131,44],[137,93],[139,78],[149,126],[151,89],[157,18],[163,83],[167,17],[173,134],[179,95],[181,47],[191,116],[193,8],[197,116],[199,196],[211,67],[223,181],[227,211],[229,43],[233,162],[239,77],[241,106],[251,169],[257,12],[263,33],[269,78],[271,2]];
const route=[[181,36],[251,228],[229,84],[197,43],[97,95],[149,48],[139,18],[179,126],[157,139],[113,81],[151,45],[199,40],[227,86],[89,33],[109,69],[263,50],[113,31],[191,38],[271,67],[97,79],[211,13],[139,5],[229,184],[251,18],[97,34],[229,43],[263,10],[211,154],[269,155],[239,168],[107,15],[139,8],[197,119],[211,67],[269,38],[271,13],[191,116],[107,99],[151,89],[173,23],[101,33],[263,217],[181,45],[241,32],[109,106],[89,40],[199,126],[179,3],[163,56],[227,211]];
const expected="233323333333333333333333333333333333333333333333331";
const M=[0];for(const g of word)M.push(M.at(-1)+Number(g));
const marks=new Set(M), U=Array.from({length:M.at(-1)+1},(_,x)=>x).filter(x=>!marks.has(x));
const W=new Map(ref);
const read=()=>U.filter(x=>![...W].some(([p,r])=>x%p===r));
function check(p,r){if(M.some(x=>x%p===r))throw Error("cover hit a mark");}
for(const [p,r] of W)check(p,r);
const first=read(), hist=[first.length];
for(const [p,r] of route){
 if(!W.has(p)||W.get(p)===r||r<0||r>=p)throw Error("not one allowed phase change");
 check(p,r);W.set(p,r);const gaps=read();hist.push(gaps.length);
 if(gaps.length>3)throw Error("barrier exceeded");
}
const last=read();
if(first.join()!=="483,760"||last.join()!=="735"||hist.join("")!==expected)throw Error("wrong path");
const changed=ref.filter(([p,r])=>W.get(p)!==r).length;
if(route.length!==50||changed!==20)throw Error("counts");
console.log({first,last,changes:route.length,changed,hist:hist.join("")});
```
