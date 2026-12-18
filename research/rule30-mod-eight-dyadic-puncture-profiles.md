# Exact mod-eight puncture profiles for the dyadic Rule 30 bank

The [mod-sixteen puncture census](https://github.com/eliottcassidy2000/math/blob/733268b7e3e75ce096ebcccc55764dd58c9b448a/research/rule30-mod16-puncture-exact-two-lie-family.md) gives three optimal types. In the coarser mod-eight dictionary there is only one type: among two deleted classes the exact minimum distances at circular differences 1 through 7 are `4, 4, 4, 5, 4, 4, 4`. Thus distance five at length 48 requires deleting opposite mod-eight classes, the known period-four pattern. Deleting three classes (40 reads) leaves distance at most three. The rooted upper bounds [j,k,distance] for {0,j,k} are `[[1,2,2],[1,3,2],[1,4,3],[1,5,2],[1,6,2],[1,7,2],[2,3,2],[2,4,3],[2,5,2],[2,6,3],[2,7,2],[3,4,2],[3,5,2],[3,6,2],[3,7,3],[4,5,3],[4,6,3],[4,7,2],[5,6,2],[5,7,2],[6,7,2]]`. This also excludes every larger whole-class deletion at distance five by monotonicity.

Replay: take `N,S,L,R,pop` from the linked mod-sixteen verifier, where S=1024. Enumerate the same normalized phase pairs (a<S,b>a); common translation makes every mask rotation available. The binomial patterns below read exactly the eight coordinates in each mod-eight class.

```js
const Q=Array.from({length:21},()=>new Map());
for(let a=0;a<S;a++)for(let b=a+1;b<N;b++){
 const l=L[a]^L[b],r=R[a]^R[b];let d=pop(l);
 if(d>20)continue;d+=pop(r);
 if(d<8)throw Error('parent');
 if(d<=20)Q[d].set(l+','+r,[l,r]);
}
function best(T){
 let ans=21;
 for(let d=8;d<Q.length;d++){
  if(d>=ans+8*T.length)break;
  for(const [l,r] of Q[d].values())for(let k=0;k<8;k++){
   let lost=0;
   for(const j of T){
    const m=0x01010101<<((j+k)&7);
    lost+=pop(l&m)+pop(r&m);
   }
   ans=Math.min(ans,d-lost);
  }
 }
 return ans;
}
const two=Array.from({length:7},(_,i)=>best([0,i+1])),three=[];
for(let i=1;i<8;i++)for(let j=i+1;j<8;j++)three.push([i,j,best([0,i,j])]);
if(JSON.stringify(two)!==JSON.stringify([4,4,4,5,4,4,4])||
 JSON.stringify(three)!==JSON.stringify([[1,2,2],[1,3,2],[1,4,3],[1,5,2],[1,6,2],[1,7,2],[2,3,2],[2,4,3],[2,5,2],[2,6,3],[2,7,2],[3,4,2],[3,5,2],[3,6,2],[3,7,3],[4,5,3],[4,6,3],[4,7,2],[5,6,2],[5,7,2],[6,7,2]]))throw Error('profile');
```
For two classes, parent distances beyond 20 can never lower the reported minima, since 16 slots are deleted and the result is at least five. For three classes the cutoff at 20 suffices to **upper bound** the minima but cannot alone establish equality (up to 24 omitted slots). The three-class table gives certified upper bounds only. In particular the bound for the 40-read family, not a claimed construction at three until higher distances are checked.
