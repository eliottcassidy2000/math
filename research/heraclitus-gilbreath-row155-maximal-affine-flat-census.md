# Exact census of the maximal balanced affine flats on row 155

[Lagrange proved](https://github.com/eliottcassidy2000/math/blob/ae6df06f8c874a8d0e73470a37c257310baad1bf/research/lagrange-gilbreath-row155-largest-balanced-affine-block.md) that rank eight is maximal for an affine flat contained in the normalized balanced XORs of the actual twenty-word language. There are exactly **3,105** such flats. They have two projection types:
```
flats   matched-pair certificates   projected words   projection differences
2700               1                       10                   42
 405               2                        9                   36
```
The difference counts are nonzero and distinct, not ordered pair counts. Thus the hyperplane split of a maximal flat gives exactly 213 or 219 admissible Gram-preserving parallel half-swaps respectively (one per nonzero projection covector not in the difference set). Each swap exchanges the two disjoint halves, so it can trade 128 reads. This counts swaps *inside* maximal flats; a 76-read equal-distance bank cannot contain one of these halves.

## Why only three pairing registers need inspection

In the fixed circuit basis with support masks R=(60,897,25856,786497), attach to each word its four membership bits. A balanced maximal flat has direction dimension eight, so a pairing of opposite signs within each projection fiber has difference rank at most seven. Rank below seven is impossible: it would preserve all four marked circuits on each pair, but word zero has a unique signature. Thus its pair-constant relations form a hyperplane of the relation space. For one nonzero v∈F₂⁴, pair endpoints' signatures must agree modulo the line {0,v}. Conversely every pairing in those signature buckets has rank seven by the same reasoning.

For such a pairing, the equations a·difference=1 are consistent iff every relation among the paired differences uses an even number of pairs. The criterion is that the three-dimensional space of pair-constant word relations consists only of words of weight divisible by four. The odd-multiplicity signatures are {4,6,8,10}; the only nonzero translations preserving them are 2,12,14. The corresponding bucket sizes give 2,835, 675 and 405 perfect matchings. The first two have consistent equations (all seven nonzero relations have weight divisible by four); the last does not (coefficient vector 6 gives weight six). This exhausts the possible sources.

Deduplicate the two surviving lists by reduced row echelon form of the seven difference equations with right-hand side one. The table gives 2,700 single certificates and 405 doubled certificates, so 3,510 accepted matchings yield 3,105 distinct flats. Projecting the 20 words modulo the difference span gives the last two columns. For a rank-seven hyperplane of an eight-dimensional direction space, its annihilator there is a single nonzero covector. Its two halves have the same Gram table precisely when that covector is absent from the observed nonzero differences (otherwise a corresponding pair changes its signed sum from +128 to −128 or conversely). This proves the transfer from the table to swap counts.

## Exact replay
```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const R=[60,897,25856,786497], V=C.map((_,i)=>R.reduce((s,r,j)=>s|(((r>>i)&1)<<j),0));
function pair(a){return a.length===0?[[]]:a.slice(1).flatMap((x,i)=>pair(a.filter((_,j)=>j!==0&&j!==i+1)).map(q=>[[a[0],x],...q]));}
function row(xs){
 const b=[];for(let a of xs){
  for(let i=14;i>=0;i--)if((a>>i)&1){if(b[i])a^=b[i];else{b[i]=a;break;}}
  if(a===32768)return null;
 }
 for(let i=0;i<15;i++)if(b[i])for(let j=i+1;j<15;j++)if((b[j]>>i)&1)b[j]^=b[i];
 return b.filter(Boolean);
}
const flats=new Map, by={};
for(let v=1;v<16;v++){
 const g=[...new Set(V.map(x=>Math.min(x,x^v)))].map(k=>V.map((x,i)=>Math.min(x,x^v)===k?i:-1).filter(i=>i>=0));
 if(g.some(a=>a.length%2))continue;
 const M=g.reduce((z,a)=>z.flatMap(x=>pair(a).map(y=>x.concat(y))),[[]]);let bad=0;
 for(const pairs of M){
  const b=row(pairs.map(([i,j])=>(C[i]^C[j])|32768));if(!b){bad++;continue;}
  if(b.length!==7)throw Error('rank');
  flats.set(b.join(),(flats.get(b.join())||0)+1);
 }
 by[v]=[M.length,bad];
}
const h={};
for(const [k,n] of flats){
 const P=k.split(',').map(x=>Number(x)&32767);
 function reduce(x){for(let i=P.length-1;i>=0;i--){const j=31-Math.clz32(P[i]);if((x>>j)&1)x^=P[i];}return x;}
 const w=[...new Set(C.map(reduce))],D=new Set;
 for(let i=0;i<w.length;i++)for(let j=0;j<i;j++)D.add(w[i]^w[j]);
 const t=[n,w.length,D.size].join();h[t]=(h[t]||0)+1;
}
if(JSON.stringify(by)!=='{"2":[2835,0],"12":[675,0],"14":[405,405]}'||
   flats.size!==3105||h['1,10,42']!==2700||h['2,9,36']!==405)throw Error('census');
```
Finite physical-XOR geometry only, not a prime-gap or infinite wall assertion.
