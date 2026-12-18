# Two lower inverse signs reopen eight periodic prime-wheel phases

**FINITE-EXACT / PERIODIC WHEEL, not prime realization.** For the minimum positive maximally fragmented right driver (2^d+1,2^(d−1),…,2), allow arbitrary top signs and at most two additional lower plus signs. With both endpoints screened, the wheel M=3·5·7·11·13 has exactly these surviving deep phases:

    d mod 60 ∈ {4,5,28,29,41,42,50,51}       (for d≥210).

Each of the eight phases has positive integer lifts for every such depth, with both lower plus signs at row 1. This sharply contrasts with [one lower plus](https://github.com/eliottcassidy2000/math/blob/dd835883dca695a1d48bfa0b32da6ae3d47ad62b/research/littlewood-gilbreath-one-lower-flip-sharp-depth-46.md), where the 13-wheel closes at finite depth. The two-sign result does not assert admissibility at every prime, all-prime labels, or consecutive primes. It extends the [anchored single-flip state](https://github.com/eliottcassidy2000/math/blob/3b964ca9cb876a24352ece42f47a693d006b1bfb/research/littlewood-gilbreath-single-lower-sign-and-seven-anchored-wheel-phases.md) using the dedicated-offset rather than scalar-cutoff view of [the signed inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/a97dd6b67db8626db6586d033a042a38e07fe49a/abstract-concepts/gilbreath-minimum-fragmentation-signed-inverse-prime-wheel.md).

## Finite certificate

On move j, D_j=2^(d−j). Let c be the excess in row 1 over its all-subtracting value. The top move is h→h±(D_j+c), x→x−2h_new. A row-1 plus then increases c by D_j: the row-2 term is unchanged, so changing its sign adds 2(D_j/2). Thus the excesses **add**, not multiply. Modulo M retain (x,h,c) and the number of plus signs, starting with h=2^d+1 and both x,x+2h units. Ignoring positivity only enlarges the test. The finite replay kills every rejected phase by move 204, even allowing a flip on the final move. The eight others have an explicit repeating 60-step residue tape.

For positivity in their integer lifts, the marked top-sign prefix below ends at J. Put B=2^(d−J). The code checks the positive prefix at a representative depth and checks that its final height minus 1, minus c if the alternating tail starts negative, exceeds B. These checks are invariant under raising d by 60: all deviations from 1 scale by the same factor. On the remaining alternating tail the contribution from c is 0 or the signed c, and the total magnitude from smaller dyadic terms is less than B. Consequently every half-gap is positive. All lower rows are positive because row 1 has nonnegative excess and the other lower rows still subtract. Translate the resulting labels by an odd lift of the initial x residue to make all labels positive and odd without changing the wheel.

## Why deeper flips do not rescue another phase

If a first deeper plus occurs at row r≥2 on move j, the next move must use plus at row r−1: otherwise its usual baseline subtraction takes twice a positive unit minus three of those units. If another flip had already been spent, this is impossible. If r≥3, the move after that likewise must use plus at row r−2 (four units minus five), requiring a third lower plus. The row exists: the active column shortens by one while this forced row index drops by one.

If exactly two flips are spent on a row-2 plus and the next row-1 plus, put D=D_j. Row 2 has persistent excess D/2. Row 1's excess after moves j+1, j+2, j+3, j+4 is respectively D, D/2, 0, −D/2. The last value makes row 1 negative if that row exists there, since its baseline is D/32. Therefore this exception can only start within the last five moves (j≥d−5); it cannot enlarge the first 204 moves at d≥210. This is an exclusion in the anchored wheel. Actual small prime labels equal to the wheel primes need separate bookkeeping, just as for the one-sign result.

## Exact replay

```js
const M=15015,P=60, mod=v=>(v%M+M)%M;
const powers=Array.from({length:P},(_,e)=>Number((1n<<BigInt(e))%BigInt(M)));
const ok=Array.from({length:M},(_,x)=>[3,5,7,11,13].every(p=>x%p));
const W=[
 [4,9718,"+-+-+++-+----+--+-+-++",1,[2,3]],
 [5,9752,"-+-+-+++-+----+--+-+-++",1,[3,4]],
 [28,14023,"+-+-+++-+----+-+++-++--+---+-+-+--",-1,[2,3]],
 [29,8597,"-+-+-+++-+----+-+++-++--+---+-+-+--",-1,[3,4]],
 [41,13081,"++--++-+--+--++-++",1,[6,7]],
 [42,6322,"-++--++-+--+--++-++",1,[7,8]],
 [50,7684,"-+-+-++--++-++++++-+---+-++++-++--+--",-1,[1,2]],
 [51,14519,"--+-+-++--++-++++++-+---+-++++-++--+--",-1,[2,3]]
];
const good=new Set(W.map(r=>r[0]));
function move(A,D){
 const B=new Set();
 for(const z of A){const h=z%M,x=(z-h)/M;
  for(const u of [mod(h+D),mod(h-D)]){
   const y=mod(x-2*u);if(ok[y])B.add(y*M+u);
  }
 }
 return B;
}
function merge(map,c,S){
 if(!S.size)return;
 const target=map.get(c);
 if(!target)map.set(c,new Set(S));else for(const z of S)target.add(z);
}
let worst=0;
for(let phase=0;phase<60;phase++) if(!good.has(phase)){
 const H=mod(powers[phase]+1),A=new Set();
 for(let x=0;x<M;x++) if(ok[x]&&ok[mod(x+2*H)]) A.add(x*M+H);
 let pools=[new Map([[0,A]]),new Map(),new Map()], death=0;
 for(let j=1;j<=204;j++){
  const D=powers[(phase-(j%60)+60)%60],next=[new Map(),new Map(),new Map()];
  for(let k=0;k<3;k++)for(const[c,S]of pools[k]){
   const T=move(S,mod(c+D));merge(next[k],c,T);
   if(k<2)merge(next[k+1],mod(c+D),T);
  }
  pools=next;if(!pools.some(A=>A.size)){death=j;break;}
 }
 if(!death)throw Error(phase);worst=Math.max(worst,death);
}
if(worst!==204)throw Error(worst);
for(const[phase,x0,pref,s0,flips]of W){
 const J=pref.length,d=180+phase;let H=(1n<<BigInt(d))+1n,C=0n;
 let x=x0,h=mod(powers[phase]+1),c=0,before;
 if(!ok[x]||!ok[mod(x+2*h)])throw Error("endpoints");
 for(let j=1;j<=J+60;j++){
  const D=powers[(phase-(j%60)+60)%60];
  const s=j<=J?(pref[j-1]==="+"?1:-1):s0*(-1)**(j-J-1);
  if(j<=J){
   const v=1n<<BigInt(d-j);H+=BigInt(s)*(v+C);
   if(flips.includes(j))C+=v;
   if(H<=0n)throw Error("prefix");
  }
  h=mod(h+s*(D+c));x=mod(x-2*h);if(!ok[x])throw Error("residue");
  if(flips.includes(j))c=mod(c+D);
  if(j===J)before=[x,h,c].join();
 }
 if([x,h,c].join()!==before || H-1n-(s0<0?C:0n)<=(1n<<BigInt(d-J)))throw Error("tail");
}
```
