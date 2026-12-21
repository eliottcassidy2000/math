# Reading the weak name inside a five-clique of cubic gauges

[Neményi's closest-pair graph](https://github.com/eliottcassidy2000/math/blob/3313c4b57a8a8c558274ad27401671e7f4dfc330/research/nemenyi-ten-slab-six-name-gauge-code-distance.md#the-nearest-neighbor-graph-is-a-union-of-five-cliques) isolates one replaceable name on each nearest-neighbor five-clique. If given that five-name core and its chart, the remaining name can be read with **7 fixed or adaptive** named opposition-pair sign reads with one lie plus one erasure. If the overall sign is also unknown, **8 fixed or adaptive** reads are sharp. This is not the budget for identifying the core among all gauges or for a read of an arbitrary physical edge.

## The observed queries in one known core

Write C for the five fixed core names and L for the five possible placements of the weak name. For a given size-five site X, the two answers for a placement j differ according to j∈X only if the gauge on C∩X changes on toggling its sixth input. There are precisely eight such core patterns. They are three singleton patterns, the single pair made up of the other two names, and the four complements of these. The exact check below tests all 360 positive-pole words with a weak slot on one fixed support, using the 2-factor/pentagon evaluation already used in the distance census. Coordinate permutations carry it to every other support.

Consequently, among the **126 opposition representatives**, each singleton question about L has three distinct physical copies (take the complementary core pattern if necessary), and each pair question has one distinct copy. The remaining 101 sites are constant on the normalized clique. These counts are 5·3+10=25 informative sites; absolute sign may also complement a known constant. Each pair of placements differs on 6 singleton reads and 6 pair reads, recovering the opposition distance twelve.

## Sharp budgets

For a fixed bank the ten coordinate-pair distances must all be at least four. One question splits the five names into two classes and contributes at most six disagreements, so at least seven are necessary. A fixed seven-read witness has one singleton on label 0, two pairs splitting labels 1–4 into two disjoint two-sets, and the four cross pairs between those two sets. For the signed version no length seven can have all coordinate distances simultaneously ≥4 and ≤3. A fixed eight-read witness uses the singletons 0,1,2,3 and the four pairs incident to label 4. Each distinct same-sign comparison is then at distance four.

For adaptive unsigned recovery, force the first answer to be erased. If only five attempts remain, the next nonconstant question has a larger side of at least three names. Its matching branch needs at least 3·5+2=17 transcripts in four further bits (5 per no-lie name, 1 per name already paying the lie). Constant questions only increase the obstruction. Thus six total cannot work. With sign unknown, force the first erasure again: six remaining attempts are insufficient because ten labels would need 10·7 transcripts, above 2⁶. The decisions below attain both bounds with no repeated physical site, by treating each copy separately. Scheduled faults after an early decision simply go unused.

## Replays

The first block starts with the factor generator from Neményi's note and checks the additional core derivative. The second independently checks the fixed witnesses and exhaustively replays the adaptive policies on all fault schedules.

```js

const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const small=Array.from({length:64},(_,i)=>i);
const pairs=small.filter(i=>pc(i)===2);
const G=[];for(let i=0;i<1<<15;i++){
 if(pc(i)!==6)continue;
 if(Array.from({length:6},(_,j)=>pairs.filter((p,k)=>(i>>k&1)&&(p>>j&1)).length).every(d=>d===2))
  G.push(new Set(pairs.filter((_,k)=>i>>k&1)));
}
const hp=pairs.filter(p=>!(p&1));const pentagons=[];
for(let i=0;i<1<<10;i++)if(pc(i)===5&&[1,2,3,4,5].every(j=>hp.filter((p,k)=>(i>>k&1)&&(p>>j&1)).length===2))
 pentagons.push(new Set(hp.filter((_,k)=>i>>k&1)));
if(G.length!==70||pentagons.length!==12)throw Error('factors');
const slab=Array.from({length:1024},(_,i)=>i).filter(i=>pc(i)===5);
function lab(S){
 const P=slab.map(u=>S.reduce((s,j,i)=>s|((u>>j&1)<<i),0));
 const out=[];
 for(const g of G)for(const h of pentagons){
  const a=new Uint32Array(8),value=x=>{
   let k=pc(x);
   if(k<3)return 1^value(63^x);
   if(k===5)return 1;
   if(k===4)return +g.has(63^x);
   return x&1?+h.has(x^1):1^+h.has(62^x);
  };
  for(let i=0;i<252;i++)a[i>>5]|=value(P[i])<<(i&31);out.push(a);
 }
 return out;
}
const B=[0,1,2,3,4,5], a=lab(B);


const bank=Array(840).fill(0);
for(let slot=0;slot<6;slot++){
 const S=[0,1,2,3,4,5];S[slot]=6;const b=lab(S);
 for(let i=0;i<840;i++){let D=0;for(let k=0;k<8;k++)D+=pc(a[i][k]^b[i][k]);if(D===24)bank[i]|=1<<slot;}
}
let count=0;for(let i=0;i<840;i++)if(bank[i]){
 const bit=bank[i],core=63^bit,g=G[Math.floor(i/12)],p=pentagons[i%12];
 if(pc(bit)!==1)throw Error("not a unique weak name");
 const value=x=>{const z=pc(x);if(z<3)return 1^value(63^x);if(z===5)return 1;if(z===4)return +g.has(63^x);return x&1?+p.has(x^1):1^+p.has(62^x)};
 const E=small.filter(x=>(x&core)===x&&pc(x)>=1&&pc(x)<=4&&value(x)!==value(x|bit));
 const one=E.filter(x=>pc(x)===1),two=E.filter(x=>pc(x)===2);
 if(E.length!==8||one.length!==3||two.length!==1||(core^one.reduce((a,b)=>a|b,0))!==two[0])throw Error("wrong core");
 count++;
}
if(count!==360)throw Error("number of weak-name charts");
```

```js
const all=[...Array(32).keys()],pc=x=>x.toString(2).replace(/0/g,"").length;
const M=all.filter(x=>pc(x)===1||pc(x)===2),copies=M.map(x=>pc(x)===1?3:1);
for(const [s,q,F] of [[false,7,[1,6,10,12,18,20,24]],[true,8,[1,2,4,8,17,18,20,24]]]){
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
  const d=F.filter(x=>pc(x&((1<<i)|(1<<j)))===1).length;
  if(d<4||(s&&d>q-4))throw Error("fixed witness");
 }
 const m=M.map(x=>s?x|((31^x)<<5):x),n=s?10:5,all=(1<<n)-1;
 const w=m.map((_,i)=>1<<(2*i)),mem=new Map();
 function go(a,b,k,c,e){
  if(pc(a|b)<=1)return a|b;
  const h=k-e;if(h<=0||pc(a)*(h+1)+pc(b)>2**h)return null;
  const key=[a,b,k,c,e].join();if(mem.has(key))return mem.get(key);
  for(let i=0;i<m.length;i++){
   if(((c>>(2*i))&3)>=copies[i])continue;
   const j=c+w[i],p=m[i],z=all^p;
   const x=go(a&z,(b&z)|(a&p),k-1,j,e);if(x===null)continue;
   const y=go(a&p,(b&p)|(a&z),k-1,j,e);if(y===null)continue;
   const E=e?go(a,b,k-1,j,0):null;if(e&&E===null)continue;
   const t=[i,x,y,E];mem.set(key,t);return t;
  }
  mem.set(key,null);return null;
 }
 const tree=go(all,0,q,0,1);if(!tree)throw Error("adaptive witness");
 for(let a=0;a<n;a++)for(let e=-1;e<q;e++)for(let s=-1;s<q;s++){
  if(e>=0&&e===s)continue;
  let T=tree,i=0;const used=new Uint8Array(M.length);
  while(Array.isArray(T)){
   if(++used[T[0]]>copies[T[0]])throw Error("reread");
   T=T[i===s?3:1+((m[T[0]]>>a&1)^+(i===e))];i++;
  }if(T!==(1<<a)||i>q)throw Error("decode");
 }
}
```
