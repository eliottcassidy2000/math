# Counting the bare two-rotation classes and the first prime distinguishing attachment

This refines the [bare-pair enumeration and fixed-contact threshold](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524) and complements the [all-order cutoff](https://github.com/eliottcassidy2000/math/commit/4a952c0e8805c69be9e06fd88e2e01cf83e78b82). Only the bare boards and exactly one distinguishing fixed vertex are classified here.

| Prime cofactor | 14-vertex bare pair classes |
|---:|---:|
| 2,158,693 | 2 |
| 2,163,467 | 1 |
| 3,513,421 | 2 |
| 3,520,009 | 2 |
| 3,550,843 | 1 |

Their class counts are not counts of rows in the necklace-reduced table. They count actual tournament isomorphism classes. In the all-order cutoff theorem, these classes are exactly the possible strong cores of two-rotation witnesses; transitive padding of length k gives k+1 placements of the unique nontrivial strong component. A mixed pair is strong because each cyclic seven-board is strong (any allowed translation step is a spanning directed cycle), and the mixed seam gives arcs in both directions.

Among **15-vertex** boards with a single fixed vertex that distinguishes the two mixed seven-orbits, the first three prime cofactors and exact class counts are:

| Prime cofactor | 15-vertex classes |
|---:|---:|
| 9,777,541 | 1 |
| 11,532,043 | 1 |
| 11,559,307 | 2 |

At the minimum cofactor 9,777,541, the 68,442,787-path board has this simple model: use two copies of the reversed interval seven-board, with steps `{4,5,6}`. Direct the cross arcs from left to right only on the matching of equal labels, and right to left off that matching. The fixed vertex loses to the left block and beats the right. Thus a single matching suffices to create the first prime case in the distinguished-contact census. This does not exclude an earlier prime cofactor at larger ambient size with two or more distinguishing contacts.

### Classification and replay

The 288 tables in the source keep the two circulants and a nonconstant necklace; attaching the fixed vertex in either distinguishing orientation gives 576 tables. The dynamic program counts paths by final vertex and subset. Trial division certifies all tested primes and composites. For each retained prime cofactor p in this calculation, p is larger than the order of the board. An automorphism group acts freely on ordered Hamilton paths, so its order divides 7p and the vertex-count factorial; it is therefore exactly C₇. Any isomorphism must conjugate the chosen rotation subgroup to itself. Its normalizer consists precisely of common nonzero scaling in F₇, independent translations on the two orbits, and optional exchange of the orbits. The fixed vertex, when present, maps to itself. Minimizing the arc-word over this explicit normalizer therefore counts exactly the unlabeled classes, without any isomorphism heuristic.

```js
const H=(a,b,s,mode)=>{const N=mode?15:14,S=1<<N,ad=new Uint16Array(N),d=new Float64Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const prime=n=>{if(n<2||!Number.isInteger(n))return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
const bare=new Map(), mark=new Map();let D=Infinity;
for(const ai of [0,3])for(let bi=0;bi<8;bi++)for(let s=1;s<127;s++)if(canon(s)){
 for(const k of [0,1,2]){
   const h=H(A[ai],A[bi],s,k), map=k?mark:bare;
   if(k)D=Math.min(D,h);
   if(prime(h/7)){let u=map.get(h)||[];u.push([ai,bi,s,k]);map.set(h,u);}
 }
}
const key=([a,b,s,mode])=>{
 const arc=(x,y)=>{if(x===14)return y>=7?mode===1:mode===2;if(y===14)return x<7?mode===1:mode===2;if((x<7)===(y<7))return A[x<7?a:b].includes((y-x+7)%7);if(x<7)return !!(s>>((y-x)%7)&1);return !(s>>((x-y)%7)&1)};
 let winner=null,N=mode?15:14;
 for(let w=0;w<2;w++)for(let t=1;t<7;t++)for(let u=0;u<7;u++)for(let v=0;v<7;v++){
 const pi=Array.from({length:N},(_,j)=>j===14?14:j<7?w*7+(t*j+u)%7:(1-w)*7+(t*(j-7)+v)%7);
 let k="";for(let x=0;x<N;x++)for(let y=x+1;y<N;y++)k+=+arc(pi[x],pi[y]);
 if(winner===null||k<winner)winner=k;
 }return winner};
const list=(map,c)=>[...map].sort(([x],[y])=>x-y).slice(0,c).map(([h,rows])=>[h/7,new Set(rows.map(key)).size]);
if(String(list(bare,99))!=="2158693,2,2163467,1,3513421,2,3520009,2,3550843,1"||
   String(list(mark,3))!=="9777541,1,11532043,1,11559307,2"||D!==20417859||
   !mark.get(68442787).some(x=>String(x)==="0,0,1,1"))throw Error("certificate");

```
