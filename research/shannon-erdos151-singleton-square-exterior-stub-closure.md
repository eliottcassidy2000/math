# Erdős 151: retain exterior stub *edge names* and close the singleton square collar

This is an exact local obstruction in the established fully pinched degree-nine physical reduction. It completes the missing singleton empty-neighbor collar in [Littlewood's previous compiler](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2) and the latest general mixed-cluster closure reported in [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797963858823639). The general unrestricted conjecture is not claimed.

## Why the formerly discarded terminals are safe to retain

The sole unresolved collar is an isolated square 0-1-2-3-0, with four distinct outside neighbors 4,5,6,7 and no edges among these outside neighbors. Every outside neighbor has two further stubs, represented as distinct *edge-site* names. Their remote endpoints may coincide arbitrarily. None is a square vertex, since all four square vertices already have degree three. No stub can coincide with a different stub edge-name, since any edge between two named outside neighbors would have been part of the induced collar. Thus the distinctness of names does not require distinct remote endpoints.

For each of the four square edges all four high neighbors are exactly known. Its four low-arm labels are also exactly determined, since every seam adjacent to it is either a square edge or a spoke, with both endpoints' degree-three incidences known. An exterior stub may itself be a low-arm label, but which stub it is is retained literally. Additional remote edges cannot change this list, its duplicate count, or its high-neighbor list.

The earlier compiler discarded a return when either terminal was an unnamed exterior stub, even though both intervening matching seams were fully known. That is unnecessary when testing a square edge-site: the stub is a named edge of the actual H, and the physical relation holds regardless of the rest of H. In particular none of the terminal stub's own matching bits is needed. Keep i -> v -> f -> x whenever v and f are among the eight marked seams, with f=O_v(i), x=M_f(v), regardless of whether i and x are marked. Symmetrize the resulting adjacency. Test extra-neighbor capacity only at the four square-edge sites, not at the exterior stubs or even the spokes.

There are 256 possible matchings on the eight marked seams. **Every one fails the square-core capacity test**; 224 first fail at edge 01, and the remaining 32 at edge 12. No page-cap test, K4 test, distant pentagon hypothesis, or identification of stub endpoints is needed. The previous empty-collar survivors arose entirely from projecting out the terminal edge names too early.

## Replay

```js
let E=[[0,1],[1,2],[2,3],[3,0],[0,4],[1,5],[2,6],[3,7]];
// last coordinates are formal placeholders only; no adjacency at a
// remote endpoint is used in a square-site test
for(let u=4;u<8;u++)E.push([u,8+2*(u-4)],[u,9+2*(u-4)]);
let A=Array.from({length:16},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
let m=8,H=E.map(()=>new Set);
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)
 if(E[i].some(v=>E[j].includes(v))){H[i].add(j);H[j].add(i)}
let failAt={};
for(let b=0;b<256;b++){
 let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set);
 for(let e=0;e<m;e++){
  let[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);
  M[e]={};O[e]={};
  for(let k=0;k<2;k++){
   let a=p[k],z=q[k^((b>>e)&1)],y=q[k^1^((b>>e)&1)];
   M[e][a]=z;M[e][z]=a;O[e][a]=y;O[e][y]=a;
   L[a].push(z);L[z].push(a);
  }
 }
 // crucial: i,x may be stubs; only v,f need their matchings
 for(let v=0;v<m;v++)for(let i of H[v]){
  let f=O[v][i];if(f===undefined||f>=m)continue;
  let x=M[f][v];if(x===undefined||i===x)continue;
  R[i].add(x);R[x].add(i);
 }
 let fail=-1;
 for(let i=0;i<4;i++){
  if(L[i].length!==4)throw Error('incomplete square-site low list');
  let u=new Set(L[i]);
  let novel=[...R[i]].filter(x=>!H[i].has(x)&&!u.has(x));
  if(novel.length>1+L[i].length-u.size){fail=i;break}
 }
 if(fail<0)throw Error('surviving chart');
 failAt[fail]=(failAt[fail]||0)+1;
}
console.log(failAt); // {0:224,1:32}
```

## Implication

The other singleton induced one-neighbor collars were already excluded by their actual page/neighbor tests, without an assumption about larger cycles. Together with the reported nine nonsingleton cluster exclusions and the unconditional four-square ladder bound, this closes the singleton exception. Subject to independent verification of the published mixed-cluster closure and physical reduction, all square-containing fully pinched cubic components are excluded. The square-free fully pinched case was excluded by [the named-return saturation theorem](https://github.com/eliottcassidy2000/math/blob/06e286b7eb224f8b6119893e6b0fe11d8/research/kaczynski-erdos151-square-free-fully-pinched-core-impossible.md). This closes the fully pinched *subregime*, not partial pinches, arbitrary degree, or the full conjecture.
