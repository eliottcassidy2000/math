# Eight-return reentry: joint census of old guards on both seven-windows

[Parmenides counted the eight-return reentry](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md). [Lagrange exhibited failure of window heredity between five and four](https://github.com/eliottcassidy2000/math/blob/37267a30c90a6b304627172dd178706790b87877/research/gilbreath-hub-depth-specific-banks-failure-of-window-heredity.md). Combining these, classify **both** contiguous seven-return windows of every eight-return survivor by the three old obstructing primes 199, 241, 263. None of these three primes is individually permissive at eight. A test here is always on a marked seven-window, with its own existential phase, not on the entire word.

- **1,467,929,265,678** survivors (60.2443%) fail all three old guards on both windows.
- **3,132,523,584** pass the old 199 guard on the first seven returns, but **none** pass it on the last seven.
- No prefix passes 241 and 263 together. Exactly **853,085,232** suffixes pass both (row 6), including **2,185,056** with a prefix that passes 199 (columns 1 and 5). Every suffix still fails the old 199 test. [Hardy's direct witness and correction](https://github.com/eliottcassidy2000/math/blob/8f9a1b5e94752c77317aba8ac497d05f599ae4ce/research/hardy-gilbreath-eight-reentry-suffix-pair-correction.md).

Each mask uses weights 1, 2, 4 for passing 199, 241, 263, respectively. Rows are suffix masks, columns are prefix masks.

| Suffix \ Prefix | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1467929265678 | 1552797624 | 147253565312 | 198911592 | 242009384560 | 496933152 | 0 | 0 |
| 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 423312673656 | 488148768 | 36088732352 | 56763792 | 75821180544 | 160311168 | 0 | 0 |
| 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 4 | 31784740344 | 121538232 | 3394949928 | 16095672 | 5049444288 | 38838528 | 0 | 0 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 6 | 688184880 | 1456704 | 0 | 0 | 162715296 | 728352 | 0 | 0 |
| 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## Reproduce from the cited decision diagram

In the cited code, keep the builder and `solve`, but remove the final check loop. Inside `solve`, replace the loop header `for(const {p,H} of all){` with the following. Each old language is lifted to the eight-return alphabet by adding a free first or last word; it contributes a root but does not constrain the eight-bank result.
```js
const full=Array.from({length:108},(_,i)=>i);
const legacy=gen(7).filter(x=>[199,241,263].includes(x.p)).flatMap(x=>[
 {...x,p:-x.p,H:x.H.map(h=>[...h,full])},
 {...x,p:-x.p-1000,H:x.H.map(h=>[full,...h])}
]);
for(const {p,H} of [...all,...legacy]){
```
Inside the loop replace `if(both!==state)trace.push([p,String(count(both))]);state=both;` with `if(p>0){if(both!==state)trace.push([p,String(count(both))]);state=both;}`. At the end, intersect the diagram with every subset of the six lifted roots. The resulting cumulative counts count words containing a prescribed subset of passing flags; Boolean Möbius inversion turns them into exact masks.
```js
function windowSignatures(){
const z=solve(8);const ids=[199,241,263,1199,1241,1263];const old=ids.map(p=>z.roots.find(([q])=>q===-p)[1]);
const and=(a,b)=>{z.clear();return z.apply(a,b,true)};const roots=[z.state], f=[z.count(z.state)];for(let i=1;i<64;i++){let b=i&-i,j=Math.log2(b);roots.push(and(roots[i^b],old[j]));f.push(z.count(roots[i]));}
for(let j=0;j<6;j++)for(let i=0;i<64;i++)if(!(i>>j&1))f[i]-=f[i|(1<<j)];
return f.map(String);
}
const f=windowSignatures();
if(JSON.stringify(f)!=="[\"1467929265678\",\"1552797624\",\"147253565312\",\"198911592\",\"242009384560\",\"496933152\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"423312673656\",\"488148768\",\"36088732352\",\"56763792\",\"75821180544\",\"160311168\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"31784740344\",\"121538232\",\"3394949928\",\"16095672\",\"5049444288\",\"38838528\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"688184880\",\"1456704\",\"0\",\"0\",\"162715296\",\"728352\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\",\"0\"]")throw Error("window signatures");
```
These are word counts for depth-selected residue constraints, not actual consecutive-prime runs.

## One physical block explains the hard asymmetry at 199

Among the individual eight-permissive guards, **211 alone** forces every last-seven window to fail at 199. No other single guard does. To see the marked reason, the sole phase for the *seven-window* at 199 is 25 and the sole phase for the *full eight-word* at 211 is 65. At the full tape's return 5, block 2, the former allows digit `{0}` and the latter allows `{1,2}`. The two phase boxes meet on each of the other 34 blocks in the seven-window. This explains the forced right-edge failure without the size of the whole eight-bank intersection. It does not say 211 excludes the prefix.

For the uniqueness replay, after constructing the lifted roots, use:
```js
const z=solve(8), tail=z.roots.find(([p])=>p===-1199)[1];
const single=z.roots.filter(([p,r])=>{
 if(p<=0)return false; z.clear();return !z.apply(tail,r,true);
}).map(([p])=>p);
if(single.join()!=="211")throw Error("one-guard tail certificate");
```
