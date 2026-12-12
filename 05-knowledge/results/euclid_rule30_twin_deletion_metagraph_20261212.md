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

## The two-step count really differs: exact correction without clean cards

The +2 count already diverges from the generic formula as follows. “Generic” denotes 4ⁿ−2n·2ⁿ−n(n−5)/2, not an assumption about these folds.

| Row t | n | Actual unmarked extensions | Deficit from generic |
| ---: | ---: | ---: | ---: |
| 4 | 9 | 250,262 | 2,648 |
| 5 | 11 | 4,145,019 | 4,196 |
| 6 | 13 | 66,879,340 | 16,480 |
| 7 | 15 | 1,072,693,061 | 65,648 |

The computation never generates all 4ⁿ labeled extensions. Label the two extras x,y by their mutual arc x→y; a signature is a pair of binary contact words. For an alternate parent copy, at least one of x,y is present (the parent itself is rigid). If k of them are present, the two parent copies have an overlap of order n−k. Enumerate all isomorphisms of k-deletion cards, including automorphisms, for k=1 and 2. For each isomorphism, specify which added vertices realize the k unmatched roles. Their contacts to the overlap are forced and when k=2 their mutual edge is forced, so there are just sixteen assignments of their outstanding contacts to the old deleted pair. When k=1 the other extra is unrestricted. Every generated chart therefore gives two labeled views of the same extension, and every alternative parent copy arises from such a chart.

Join the two signature codes in a sparse disjoint-set structure for every chart. The number of successful joins is the number of signatures lost to identifications; all untouched signatures count separately. This works even when many duplicate parent copies do not have a single valid intermediate replacement. The t=7 scan touched about 1.93 million signatures rather than the full 1.07 billion. As independent small tests, direct canonical labeling of all signatures at t=2 and 3 gives 347 and 13,542, matching the chart replay. No formula for the deficit at all rows is asserted.

```js

function fold(t){
 const n=2*t+1,F=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
 let a=new Uint8Array(n+4),b=new Uint8Array(n+4);const c=t+2;a[c]=1;
 for(let s=1;s<=t;s++){
  for(let i=c-s;i<=c+s;i++)b[i]=a[i-1]^(a[i]|a[i+1]);
  [a,b]=[b,a];
  for(let j=0;j<=s;j++){const d=a[c+j-s]; F[t-s][t+j]=d;F[t+j][t-s]=1-d;}
  for(let j=0;j<s;j++){const d=a[c+s-j]; F[t-j][t+s]=d;F[t+s][t-j]=1-d;}
 }return F;
}
function charts(t){
 const F=fold(t),n=F.length,Q=2**n,idx=Array.from({length:n},(_,i)=>i),x=n,y=n+1;
 function card(del){const V=idx.filter(i=>!del.includes(i));let c=V.map(()=>0),k=1,key;
  while(true){const S=V.map((v,i)=>{const counts=Array(k).fill(0);for(let a=0;a<V.length;a++)counts[c[a]]+=F[v][V[a]];return c[i]+':'+counts.join(',');});
   const U=[...new Set(S)].sort(),dict=new Map(U.map((z,i)=>[z,i]));c=S.map(z=>dict.get(z));key=U.join(';')+'|'+c.slice().sort((a,b)=>a-b).join(',');
   if(U.length===k||U.length===V.length)break;k=U.length;
  }return {V,c,key,del};
 }
 function isos(J,O,visit){if(J.key!==O.key)return;const m=[];function go(i,used){if(i===J.V.length){visit(m);return;}
   const v=J.V[i];for(let q=0;q<O.V.length;q++){const u=O.V[q];if((used&(1<<q))||J.c[i]!==O.c[q])continue;
   if(!J.V.slice(0,i).every(j=>F[j][v]===F[m[j]][u]))continue;m[v]=u;go(i+1,used|(1<<q));}
  }go(0,0);
 }
 const parent=new Map();let merges=0,moves=0;
 function root(a){let q=parent.get(a);if(q===undefined){parent.set(a,a);return a;}while(q!==a){const r=parent.get(q);parent.set(a,r);a=q;q=r;}return a;}
 function move(m,outs,X,Y){
  const E=(a,b)=>a<n&&b<n?F[a][b]:a===x&&b===y?1:a===y&&b===x?0:a<n?((b===x?X:Y)>>a)&1:1-(((a===x?X:Y)>>b)&1);
  let [u,v]=outs;if(!E(u,v))[u,v]=[v,u];let A=0,B=0;
  for(let j=0;j<n;j++){A|=E(m[j],u)<<j;B|=E(m[j],v)<<j;}const f=X+Q*Y,g=A+Q*B;
  if(f===g)return;moves++;const ff=root(f),gg=root(g);if(ff!==gg){parent.set(ff,gg);merges++;}
 }
 const counts=[];
 for(let k=1;k<=2;k++){
  let cards=[];for(let i=0;i<n;i++)if(k===1)cards.push(card([i]));else for(let j=i+1;j<n;j++)cards.push(card([i,j]));
  let cases=0;for(const J of cards)for(const O of cards)isos(J,O,m=>{
   cases++;if(k===1){
    const j=J.del[0],o=O.del[0];let base=0;for(const i of J.V)base|=F[i][j]<<m[i];
    for(let e=0;e<2;e++){m[j]=n+e;const outs=[o,n+1-e];for(let p=0;p<2;p++)for(let z=0;z<Q;z++)if(e===0)move(m,outs,base|(p<<o),z);else move(m,outs,z,base|(p<<o));}
   }else{
    let [j,l]=J.del;if(!F[j][l])[j,l]=[l,j];m[j]=x;m[l]=y;let A=0,B=0;for(const i of J.V){A|=F[i][j]<<m[i];B|=F[i][l]<<m[i];}
    const [u,v]=O.del,P=[0,1<<u,1<<v,(1<<u)|(1<<v)];for(const p of P)for(const q of P)move(m,O.del,A|p,B|q);
   }
  });counts.push({k,cases,merges,moves});
 }
 const generic=Q*Q-2*n*Q-n*(n-5)/2,actual=Q*Q-merges;
 return {t,n,actual,generic,delta:actual-generic,counts,touched:parent.size};
}

const expected=[250262,4145019,66879340,1072693061];
for(let t=4;t<=7;t++){
 const out=charts(t);
 if(out.actual!==expected[t-4])throw Error(JSON.stringify(out));
 console.log(out);
}
```
