# Why 18 disjoint witnesses are not enough for the 19-address late sieve

On the [two post-199 Gilbreath hull lists](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md), the largest collection of starts with pairwise disjoint eligible late offsets has size **18**, but a common bank requires **19** addresses. Moreover there is a 21-start certificate for the lower bound, without a full hitting-set search:

* Eleven starts each force one singleton.
* Five other starts have pairwise disjoint offset sets, away from the singletons and the final block. They cost five.
* The remaining five starts give the masks {2,722,776}, {2,540}, {510,722}, {510,572,776}, {540,722}. If 722 is chosen, the second and fourth masks still need separate addresses. If 722 is omitted, the fifth and third masks force 540 and 510; those miss the first. Hence this block costs three.

The literal five-mask obstruction is a substitute for a packing lower bound; it is not an assertion that these masks form an ordinary pentagon graph. Archive parallels: the [pentagon card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) suggests checking a five-way obstruction after pair checks, and the [shared-bank phase card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) warns that joint constraints can remain after each individual family is handled.

Direct replay of the 21 named starts follows. For the packing upper bound, separately run the parent enumeration to obtain both entire late-mask lists: turn local bits into common-address bits; remove supersets (a disjoint packing can always substitute a contained mask); then enumerate disjoint subsets of the resulting 49 masks. Exact recursion is below. No claim about unbounded prime starts or about the Gilbreath apex.

```js
const H=[[0,2,6,14,30,152,156,164,180,212,216,224,240,246,510,512,516,524,540,572,576,584,600,722,726,734,750,756],[0,2,6,14,30,152,156,164,180,212,216,224,240,266,510,512,516,524,540,572,576,584,600,722,726,734,750,776]];
const cert=[[756,121641772675517,[6]],[756,198308154297347,[152]],[776,139669057531097,[224]],[756,946318704694457,[0]],[776,436643177914037,[2,722,776]],[776,12956132472377,[512,600]],[776,156524600074937,[266]],[756,584918994082517,[734]],[776,147131945773907,[516]],[756,109464635363177,[164,180,726]],[756,300715851769427,[2,540]],[756,482919861006677,[584]],[776,786493024550327,[510,722]],[756,454104103125767,[156,212]],[776,588726444539327,[510,572,776]],[756,846139169498717,[524]],[756,247175873207357,[14,216]],[756,951976069697747,[30]],[756,1923441282857,[246,576]],[776,601623101822837,[750]],[756,83876015576447,[540,722]]];
const P=Array.from({length:738},(_,i)=>i+2).filter(x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;});
for(const [h,n,w] of cert){const t=H.find(x=>x.at(-1)===h);
 if(n<740||n>1e15||P.some(p=>p<=199&&t.some(x=>(n+x)%p===0)))throw Error('not survivor');
 const a=t.filter(x=>P.some(p=>p>199&&(n+x)%p===0));
 if(a.join()!==w.join())throw Error('mask');}
function packing(M){
 const bits=x=>x.toString(2).replaceAll('0','').length;
 const V=[...new Set(M)].sort((a,b)=>bits(a)-bits(b)).filter((x,i,R)=>!R.slice(0,i).some(y=>(x&y)===y));
 let best=0;function dfs(j,F,k){best=Math.max(best,k);for(let i=j;i<V.length;i++)if(!(F&V[i]))dfs(i+1,F|V[i],k+1);}
 dfs(0,0,0); return [V.length,best];
}
// With B from the parent replay: packing(B.flat()) returns [49,18].
```
