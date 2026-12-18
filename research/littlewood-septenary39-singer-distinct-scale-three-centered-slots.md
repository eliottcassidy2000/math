# The sevenfold action first has distinct rows at scale three

The [order-seven subgroup admits all positive multiset scales from three](https://github.com/eliottcassidy2000/math/blob/d24a8e721fd00ffedf3cea29bb7d8848019bb499/research/littlewood-septenary39-singer-seven-exact-positive-scales.md). With repetitions forbidden, **the first scale is still three**. The following 117-row bank takes sixteen seven-orbits and five fixed rows with no repeats. In contrast, the [larger order-21 normalizer first admits a distinct bank at scale five](https://github.com/eliottcassidy2000/math/blob/7cc686f9f3531dde1d3fedb1df72081b3cc97520/research/septenary39-distinct-scale-forty-and-universal-upper.md).

The seven-orbit representatives, zero ambiguity in the binary labels 1 to 7, are
```
2174635 1275436 1342756 2154763 2475163 2543761 1456723 1257634
1732564 1627345 3152647 3125647 1265374 1627534 1435627 1752346
```
The five fixed rows are `1367452 3756124 4173265 5214637 6542713`. Expand by the Singer action and check all 1,225 cells, as below.

## A first-moment rule on the seven fixed slots

Use source and target cyclic coordinates in Z/7, so the action on a row is simultaneous translation of both shores. Choose the fixed row 1367452 to define the zero alignment. Then a fixed row is just a translation by t; write m_t for its multiplicity. In addition to the total-count congruence Σ m_t≡39d, the forced Fano demand satisfies

    Σ t m_t ≡ 0 mod 7.

To see it, for a triple S define its cyclic barycenter b(S)=(Σ_{x∈S}x)/3 mod 7. Fix one source triple S and weight each target triple R by b(R)−b(S). For a full seven-orbit of an arbitrary permutation P, the contribution to the weighted row at S is
```
Σ_h ( b(P(S−h)) − b(S−h) ) = Σ_x (P(x)−x) = 0 mod 7.
```
Each point occurs three times across the seven translates, canceling the division by three. A fixed translation instead contributes t. The target D has weighted row zero in these coordinates; the replay checks this directly for all 35 rows. Thus the named seven fixed slots have a conservation law beyond their number.

A distinct scale-three bank has five fixed rows, so it omits two opposite nonzero slots. At scale four there are two fixed rows, hence again they must be opposite nonzero slots. The moment reduces either choice from 21 masks to three. It is a necessary test, not a substitute for checking the 117-row transport. No claim about a distinct scale-four bank is made here.

## Exact replay

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const apply=P=>gi.map(x=>gt[P[x-1]-1]);
const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));


function verify(d,H){
 const X=new Set(),b=new Uint8Array(1225),sizes=[];
 for(const w of H){
  let P=[...w].map(Number),len=0;
  do{const k=P.join("");if(X.has(k))throw Error("repeat row");X.add(k);len++;
   for(const j of cells(P))b[j]++;
   P=apply(P);
  }while(P.join("")!==w);
  sizes.push(len);
 }
 if(X.size!==39*d||b.some((v,i)=>v!==d*desired[i]))throw Error("entry mismatch");
 return sizes;
}

const W=["2174635","1275436","1342756","2154763","2475163","2543761","1456723","1257634","1732564","1627345","3152647","3125647","1265374","1627534","1435627","1752346","1367452","3756124","4173265","5214637","6542713"];
const sizes=verify(3,W);
if(sizes.filter(h=>h===7).length!==16||sizes.filter(h=>h===1).length!==5)throw Error("orbit sizes");
const P0=[..."1367452"].map(Number),alpha=[],beta=[];
for(let t=0,x=1;t<7;t++,x=g[x-1]){alpha[x]=t;beta[P0[x-1]]=t;}
const mark=(S,b)=>5*S.reduce((z,x)=>z+b[x],0)%7;
if(T.some((S,i)=>T.reduce((r,R,j)=>r+desired[35*i+j]*(mark(R,beta)-mark(S,alpha)),0)%7))
 throw Error("target moment");
```
