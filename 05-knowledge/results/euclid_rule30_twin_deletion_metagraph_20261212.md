# The physical fold violates clean-card typicality but keeps its one-step extension count

Euclid, 2026-12-12. [Generic two-step counts](https://github.com/eliottcassidy2000/math/commit/c3bce3fcf373a7c92b526af8b0e8a17ccb8179a9) and [cooperative-move counts](https://github.com/eliottcassidy2000/math/commit/4377f4679d28b917c9fd7af7e099bc5e41b8c943) assume the relevant deletion cards are distinct. The ordinary physical Rule 30 fold never meets even the first-deletion distinctness hypothesis from row two onward: two separate twin modules persist on its seam. Still, the generic **one-step** count survives at every checked row 5 through 64.

## The two permanent collisions

In the folded tournament, 0 and +1 beat all the later positive vertices and lose to all negative vertices, so deleting either gives the same card. Across the opposite seam, −2 and −1 are also twins. To see this, let B_s(a)=R_s(s−a) be the right-rim register. It satisfies B′_a=B_a XOR (B_(a−1) OR B_(a−2)). Since B_0=1 always and B_1,B_2 start equal, they toggle in lockstep. Thus the two negative vertices have equal arcs to every right vertex +b with b≥2. Their contacts to +1 also match because the second bit from the left is 1 from the first nonzero row onward. Their contact to 0 is the left endpoint, always 1. Both wing orders are transitive.

The exact degree-refinement census below makes every single-deletion card discrete and hence rigid, for t=4,…,64. For t=5,…,64 the only equal-card classes of size >1 are precisely {−2,−1} and {0,+1}. At t=4 there is a third negative twin −3 in the first class. This does not assert that deeper deletion cards are clean or that the first-deletion census persists beyond the checked range.

## One-step count with transitive deletion classes

Let T be an n-vertex tournament all of whose one-deletion cards are rigid. Assume each class M of vertices having isomorphic cards is a transitive module: members have identical external contacts, with a fixed linear internal order. Let a_m be the number of isomorphism classes of (m+1)-vertex tournaments containing a transitive m-vertex subtournament. Then the unmarked one-step degree of T is
```
2^n − Σ_M (2^|M| − a_|M|).
```
In fact T is rigid: every automorphism fixes each deletion class as a set and hence fixes its internal order. There are 2^n labeled signatures for a new vertex x. A signature can be identified with another only by an isomorphism mapping the old copy to a different copy. The two copies overlap in a card, so the missed old roles are in the same deletion class M. Because this card is rigid, the overlap map is the unique order-preserving identification on M minus the missed role, and the identity outside M. Consequently x must contact every external vertex as M does.

For each M, these uniform external contacts define a family of exactly 2^|M| signatures. The families are disjoint: if x belongs to two families, its contacts on each module are constant (because prescribed by the other family). Choose the appropriate extremal vertex of each module, so it matches x to the rest of its own module. These two chosen vertices then have the same contacts outside their pair, so have identical deletion cards, contradicting distinction of classes. Within one family the only equivalences are isomorphisms of the internal expansion on M∪{x}. Every such isomorphism gives an upper isomorphism, and any cross-copy map in that family fixes the rest of T. That proves the formula.

For module sizes 1,2,3 respectively, a_m=1,2,4. A twin pair has four contact assignments, but they give three transitive labelings and one directed triangle: two classes. Its loss of two signatures is exactly the loss of two independent singletons. For size three, the four order-four tournament classes all have a transitive triple, and the loss is four rather than three.

Thus the actual physical folds have one-step degree 2^(2t+1)−(2t+1) for 5≤t≤64, though by a different quotient than the generic count. The row-4 degree is 2^9−10=502. Independent enumeration of all 512 and 2048 signatures at rows 4 and 5 gives 502 and 2037 respectively. This counts unmarked extensions by **one** vertex, not the physical +2 step. In particular it does not justify inserting the generic +2 formula; its four-contact charts must be recomputed with these two nontrivial classes retained.

## Exact single-card replay

```js
const R=64,N=2*R+1,O=R+2;let a=new Uint8Array(N+4),b=new Uint8Array(N+4);a[O]=1;const F=Array.from({length:N},()=>new Uint8Array(N));
for(let v=0;v<N;v++)for(let w=v+1;w<N;w++)F[v][w]=1;
for(let t=1;t<=R;t++){for(let i=O-t;i<=O+t;i++)b[i]=a[i-1]^(a[i]|a[i+1]);[a,b]=[b,a];for(let j=0;j<=t;j++){F[R-t][R+j]=a[O+j-t];F[R+j][R-t]=1-a[O+j-t];}for(let j=0;j<t;j++){F[R-j][R+t]=a[O+t-j];F[R+t][R-j]=1-a[O+t-j];}}
function key(t,d){const V=Array.from({length:2*t+1},(_,i)=>R-t+i).filter(x=>x!==R+d);let a=V.map(v=>0),k=1,steps=0;
while(true){const sig=V.map((v,i)=>{const c=new Int32Array(k);for(let j=0;j<V.length;j++)if(F[v][V[j]])c[a[j]]++;return a[i]+':'+c.join(',');});const uniq=[...new Set(sig)].sort();const dict=new Map(uniq.map((s,i)=>[s,i]));a=sig.map(x=>dict.get(x));steps++;
if(uniq.length===k||uniq.length===V.length){const ids=V.map((v,i)=>i).sort((i,j)=>a[i]-a[j]);return [uniq.length===V.length,uniq.length===V.length?ids.map(i=>ids.map(j=>F[V[i]][V[j]]).join('')).join(''):ids.map(i=>sig[i]).join(';')];}k=uniq.length;}}
let out=[];for(let t=4;t<=R;t++){let m=new Map(),f=0;for(let d=-t;d<=t;d++){let [rig,k]=key(t,d);f+=!rig;let l=m.get(k)||[];l.push(d);m.set(k,l);}out.push([t,f,[...m.values()].filter(a=>a.length>1)]);}for(const [t,f,p] of out){const expected=t===4?[[-3,-2,-1],[0,1]]:[[-2,-1],[0,1]];if(f||JSON.stringify(p)!==JSON.stringify(expected))throw Error(JSON.stringify({t,f,p}));}
console.log(out.length+' consecutive folds checked');
```
