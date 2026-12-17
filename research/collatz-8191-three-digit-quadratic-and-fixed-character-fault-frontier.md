# Three Pell digits, one compound character, and exact noisy linear banks

**FINITE-EXACT on the marked length-29 square repair.** On the four rays and two cooling lengths in the [unsigned trace audit](https://github.com/eliottcassidy2000/math/blob/6e64746689d496cedfc799f8431ed6eb0c0cf6b7/research/hardy-collatz-8191-reads-next-five-adic-pell-digit.md), the degree-39 trace T over F_8191 has values {1427,2020}, {3230,8117}, {1588} for c/5 mod25 equal to 4,9,19. Instead of keeping all five phases, recover only the three digit labels.

One ternary character of a quadratic in T suffices, with smallest possible degree 2:

```
Legendre((T−1588)(T−10)) = −1, +1, 0 for labels 4, 9, 19 respectively.
```

There are exactly 1,029 successful monic quadratic choices. This is one Legendre evaluation **after** evaluating the trace and multiplying the two factors, not a single shifted-linear read of the trace, nor a read of the raw seed. If zero is suppressed into either sign, this one read cannot output three labels.

If the observations must remain distinct shifted-linear characters of T (zero retained), the exact fixed-bank budget is as follows. The shift cutoff is the smallest possible largest nonnegative shift *at the stated minimum number of reads*.

| Cross-label distance | Corrects | Minimum shifts | Sharp cutoff | Attaining bank |
|---:|---|---:|---:|---|
| 1 | clean | 2 | 3 | 1,3 |
| 2 | one erasure | 3 | 21 | 7,11,21 |
| 3 | one wrong | 5 | 21 | 7,9,11,18,21 |
| 4 | one wrong, one erasure | 6 | 30 | 1,3,7,11,21,30 |
| 5 | two wrong | 8 | 30 | 1,3,7,9,11,18,21,30 |

The [five-phase version](https://github.com/eliottcassidy2000/math/blob/f052c0b1f91c625de56425c45bcde43fe7da1895/research/collatz-29-five-phase-trace-sharp-low-shift-character-banks.md) has different budgets, and its optimal-size one-lie cutoff 13 is actually earlier than the digit cutoff 21: saving a report changes the physical deadline. The [residue precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggests keeping phase recovery separate from a function of that phase. None of these reads certifies the join or screens arbitrary local seeds.

## Proof and exact search

A ternary report separating three nonempty labels must be constant within each label and send one entire label to zero. A linear polynomial can only send the singleton class to zero, but `T−1588` has opposite signs within the 9 class. A monic quadratic that zeros either two-point class is their unique root-pair product, and neither works. All other possibilities have factor `T−1588`; enumerate the second root in F_8191 to get the exact 1,029 count.

For fixed linear reads, only the eight pairs across different labels need separation. A shift has an eight-bit distinction mask; the 8,191 shifts yield just 19 masks. Distance d is exact coverage of each of the eight pairs at least d times. This is equivalent to correction of t wrong plus e erased coordinates when d≥2t+e+1: if the distance is smaller, erase up to e differing coordinates and split the remaining disagreements between the two codewords. The code below enumerates how many copies to take from each mask type, limiting availability by the shift cap. Copies with the same mask are interchangeable for this objective, and the code uses different physical shifts for all of them. It proves both the minimum read count (using the full range) and the earliest endpoint for that count.

```js
const p=8191,A=[1427,2020,3230,8117,1588],label=[0,0,1,1,2];
const sq=new Uint8Array(p);
for(let i=1;i<p;i++)sq[i*i%p]=1;
function chi(x){x=(x%p+p)%p;return x===0?0:sq[x]?1:-1}
function good(f){
 const Z=A.map(x=>chi(f(x)));
 return Z[0]===Z[1]&&Z[2]===Z[3]&&new Set([Z[0],Z[2],Z[4]]).size===3;
}
if(good(x=>x-1588)||good(x=>(x-1427)*(x-2020))||good(x=>(x-3230)*(x-8117)))throw Error("other roots");
const goodS=Array.from({length:p},(_,i)=>i).filter(t=>good(x=>(x-1588)*(x-t)));
if(goodS.length!==1029||goodS[0]!==10||String(A.map(x=>chi((x-1588)*(x-10))))!=="-1,-1,1,1,0")throw Error("compound");
const pairs=A.flatMap((_,i)=>A.flatMap((_,j)=>j>i&&label[i]!==label[j]?[[i,j]]:[]));
const T0=new Map();
for(let b=0;b<p;b++){
 const Z=A.map(x=>chi(x+b));
 const m=pairs.reduce((s,[i,j],k)=>s|((Z[i]!==Z[j]?1:0)<<k),0);
 if(!T0.has(m))T0.set(m,[]);T0.get(m).push(b);
}
const M=[...T0];if(M.length!==19)throw Error("masks");

function search(n,q,cap){
 const T=M.map(([m,V])=>[m,V.filter(x=>x<=cap).slice(0,n)]).filter(x=>x[0]&&x[1].length).sort((a,b)=>a[1].at(-1)-b[1].at(-1));
 const D=new Uint8Array(8),W=[];
 const tail=Array.from({length:T.length+1},()=>new Uint16Array(8));
 for(let i=T.length-1;i>=0;i--)for(let j=0;j<8;j++)tail[i][j]=tail[i+1][j]+((T[i][0]>>j&1)?T[i][1].length:0);
 function dfs(i,n){
  if(D.every(x=>x>=q))return [...W];
  if(i>=T.length||D.some((x,j)=>x+Math.min(n,tail[i][j])<q))return null;
  const [m,V]=T[i];let lim=Math.min(n,V.length);
  for(let k=0;k<=lim;k++){
   const s=dfs(i+1,n-k);if(s)return s;
   if(k<lim){for(let j=0;j<8;j++)D[j]+=m>>j&1;W.push(V[k]);}
  }
  for(let j=0;j<8;j++)D[j]-=(m>>j&1)*lim;
  W.length-=lim;
  return null;
 }
 return dfs(0,n);
}

const E=[[1,2,3],[2,3,21],[3,5,21],[4,6,30],[5,8,30]];
for(const [d,n,h] of E){
 if(!search(n,d,h)||search(n,d,h-1)||search(n-1,d,p-1))throw Error("frontier "+d);
}
```

## A raw-seed polynomial character needs degree at least 42

This is a different degree from the minimum degree of an ordinary interpolating polynomial. The polynomial is now fed the raw seed residue in F_8191, and its *ternary quadratic character* is the only report. It must assign one whole digit fiber zero. The two fibers of size 78 therefore cannot be its zero set if the degree is below 78. The remaining 39-point fiber forces the factor P(x), the monic product of its 39 distinct linear roots. Up to a nonzero scalar, every candidate through degree 41 is consequently P times a monic polynomial of degree at most two. Directly checking those 1+8191+8191² possibilities yields none. The degree-78 composition in the main result gives an upper bound. The sharp raw-seed degree is not determined.

To replay, obtain F = [list4, list9, list19] from the [unsigned trace audit](https://github.com/eliottcassidy2000/math/blob/6e64746689d496cedfc799f8431ed6eb0c0cf6b7/research/hardy-collatz-8191-reads-next-five-adic-pell-digit.md), retaining its ordering. Then run:

```js
const p=8191,sq=new Int8Array(p);
for(let x=1;x<p;x++)sq[x*x%p]=1;
for(let x=1;x<p;x++)if(!sq[x])sq[x]=-1;
const chi=x=>sq[(x%p+p)%p];
const A=F.slice(0,2).map(S=>S.map(x=>[x,chi(F[2].reduce((s,y)=>s*(x-y)%p,1))]));
const Z=[];
for(let k=0;k<78;k++) Z.push([A[0][k][0],A[0][k][1]],[A[1][k][0],-A[1][k][1]]);
function works(f){const T=Z.map(([x,w])=>w*chi(f(x)));return T[0]!==0&&T.every(v=>v===T[0]);}
if(works(x=>1))throw Error("degree 39");
for(let b=0;b<p;b++)if(works(x=>x+b))throw Error("degree 40");
const r=new Int32Array(Z.length);
for(let a=0;a<p;a++){
 for(let i=0;i<Z.length;i++){const x=Z[i][0];r[i]=(x*(x+a))%p;}
 for(let b=0;b<p;b++){
  const y=r[0]+b, t=Z[0][1]*sq[y>=p?y-p:y];if(!t)continue;
  let i=1;
  for(;i<Z.length;i++){const y=r[i]+b;if(Z[i][1]*sq[y>=p?y-p:y]!==t)break;}
  if(i===Z.length)throw Error("degree 41");
 }
}
```
