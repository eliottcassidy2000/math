# All 1,772,280 balanced rank-seven flats on row 155

**FINITE-EXACT.** On the 20-word row-155 language there are **1,327,590 movable** balanced 128-read affine flats, with exactly one nontrivial translated partner each, and **444,690 rigid** ones. This extends the [rank-eight census](https://github.com/eliottcassidy2000/math/blob/cc63f18a8360ad35940fcce04b3686e9acffcd37/research/heraclitus-gilbreath-row155-maximal-affine-flat-census.md). These blocks do not fit into a single 76-read uniform bank.

## Exhaustive search by matched pairs and hyperplanes

Start from any balanced rank-seven flat a+U. Its word projections onto U's dual give fibers. In each fiber pair opposite signs at a. The ten differences have rank at most eight because they annihilate U, and at least seven by the [singleton circuit-signature obstruction](https://github.com/eliottcassidy2000/math/blob/ae6df06f8c874a8d0e73470a37c257310baad1bf/research/lagrange-gilbreath-row155-largest-balanced-affine-block.md).

* At rank eight, the equations for the matched differences (each demands value one) define the flat itself. Pair-constant relations form a two-dimensional subspace of the four-dimensional circuit space. Enumerate the annihilator of that subspace in the space of four-bit membership signatures. Within each coset, enumerate perfect matchings, and deduplicate the consistent rank-eight equation systems. This gives **422,550** flats.
* At rank seven, the same equations define a balanced rank-eight superflat, so the original flat is a half of one of the 3,105 superflats. Every superflat can be recovered by the same pairing enumeration: its pair signature differences lie on a line, which lies in one of the enumerated two-spaces. Thus inspecting all hyperplanes in all those superflats completes the list.

## Exactly which flats can translate

By the [annihilator rule](https://github.com/eliottcassidy2000/math/blob/455e50c248954da4a2bf6c299b3151ee890f965f/research/gauss-gilbreath-row155-extend-shannon-to-21-banks.md), all legitimate shifts for a fixed rank-seven U form a linear subspace modulo U. The union of the shifted copies remains balanced. A shift space of dimension two would produce a rank-nine balanced affine flat, so the space has dimension at most one. Therefore the two halves of every legitimate swap are distinct from the halves of every other legitimate swap. Heraclitus's 663,795 swaps give 1,327,590 movable flats.

No such movable half has a rank-eight matching: in a legitimate swap, the smaller direction's projection identifies no two occupied projection fibers of the larger direction. Thus all pairing differences still annihilate the rank-eight direction. The replay verifies the disjointness independently.

Finally, of the non-swap halves in the 3,105 superflats, **22,140** normalized equation systems are absent from the rank-eight matching list. This exception is why adding only rank-eight matching flats and swap halves undercounts. The rigid total is 422,550+22,140=444,690. A half whose displayed split is not a swap cannot have a different swap: any movable half has the same projection fibers as its movable completion, and in that case pairing rank is exactly seven. Its matching equations then uniquely determine the same rank-eight completion for every matching, because all within-fiber differences annihilate that completion and have rank at least seven. Thus no non-swap half enters the movable count from another superflat.

## Exact replay

Augmented equation bit 15 is the right-hand side. A canonical RREF key gives exact deduplication of equations describing affine flats, not simply a projected signature census. A split is encoded by a nonzero covector in the quotient by the larger flat's difference span.
```js

const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const R=[60,897,25856,786497],V=C.map((_,i)=>R.reduce((s,r,j)=>s|(((r>>i)&1)<<j),0));
function pair(a){return a.length===0?[[]]:a.slice(1).flatMap((x,i)=>pair(a.filter((_,j)=>j!==0&&j!==i+1)).map(q=>[[a[0],x],...q]));}
function row(xs){
 const b=[];for(let a of xs){
  for(let i=14;i>=0;i--)if((a>>i)&1){if(b[i])a^=b[i];else{b[i]=a;break;}}
  if(a===32768)return null;
 }
 for(let i=0;i<15;i++)if(b[i])for(let j=i+1;j<15;j++)if((b[j]>>i)&1)b[j]^=b[i];
 return b.filter(Boolean);
}
const subs=new Map();
for(let x=1;x<16;x++)for(let y=1;y<16;y++)if(x!==y){const L=[0,x,y,x^y].sort((a,b)=>a-b);subs.set(L.join(),L);}
const by=[], A=new Set(), B=new Set();
for(const L of subs.values()){
 const key=x=>Math.min(...L.map(y=>x^y));
 const g=[...new Set(V.map(key))].map(k=>V.map((x,i)=>key(x)===k?i:-1).filter(i=>i>=0));
 if(g.some(a=>a.length%2))continue;
 const M=g.reduce((z,a)=>{const P=pair(a);return z.flatMap(x=>P.map(y=>x.concat(y)))},[[]]);let counts=[0,0,0];
 for(const Q of M){
  const H=row(Q.map(([i,j])=>(C[i]^C[j])|32768));
  if(!H){counts[0]++;continue;}
  if(H.length===7){A.add(H.join());counts[1]++;}else if(H.length===8){B.add(H.join());counts[2]++}else throw Error('rank');
 }
 by.push([L.join(),counts]);
}

const bit=x=>{let q=0;for(;x;x&=x-1)q^=1;return q};
let cnt=0,old=0,over=0;const extra=new Set();
for(const key of A){
 const Q=key.split(',').map(Number),U=Q.map(x=>x&32767);
 const z=Q.map(x=>31-Math.clz32(x&32767));
 const reduce=x=>{for(let i=Q.length-1;i>=0;i--)if((x>>z[i])&1)x^=U[i];return x};
 const S=[...new Set(C.map(reduce))],D=new Set(S.flatMap(x=>S.map(y=>x^y)));
 const F=Array.from({length:15},(_,i)=>i).filter(i=>!z.includes(i));
 for(const c of F.reduce((T,i)=>T.concat(T.map(x=>x^(1<<i))),[0])){
  if(!c)continue;if(D.has(c)){for(const b of [c,c|32768]){const k=row(Q.concat(b)).join();if(B.has(k))over++;else extra.add(k);}continue;}
  cnt++;
  if(B.has(row(Q.concat(c)).join()))old++;
  if(B.has(row(Q.concat(c|32768)).join()))old++;
 }
}
if(A.size!==3105||B.size!==422550||cnt!==663795||old!==0||over!==211680||extra.size!==22140)throw Error("census");
```
