# Fourteen physical cells jointly decode the quarter-phase Petersen board

**Exact for fixed banks, one wrong physical reply, both rails, after restricting the original parameter to an explicit infinite progression.** The [144-wrap board](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) gives sixteen raw reads with all fifteen edge cells pinned. [Separate shared calibration](https://github.com/eliottcassidy2000/math/blob/5413a6a685df77ab4e44745e45c449939d437e23/research/collatz-quarter-phase-optimal-fixed-shared-baseline.md) gives the baseline vector in seven reads. Here **no separate calibration and no pinned edges** are needed: fourteen cells recover the scale and the lower/upper choice simultaneously. The cells occupy only ten product values. This is not robust to one wrong product value corrupting every cell at that value.

## A price on the physical menu

Use the same coefficients a_i, orders m_i=(a_i N−d_i)/4 and m_i+12, and quotient parity after removing the known product parity. If a cell P separates the two candidates at i, it crosses a multiple k: k m_i ≤ P < k(m_i+12) for some positive k. On the entire square, k is bounded independently of N. Thus 4P/N lies O(1/N) from the positive integer k a_i, and all vertices separated by a single cell must come from the same integer y once N is large. The aperture gives y≤8555. Charge one to each of the nine vertices other than vertex 5, zero to vertex 5. The only threefold divisibility values in range are 4032, 7488, 8064, all contain vertex 5, and no value is fourfold. Each physical cell pays at most two. A fixed bank must separate the two orders at every charged vertex at least three times, so 2b≥27. This argument allows any cells in the square, not just pure edges or integral multiples of the original template.

## How the extra cell locations are bought

For each row (y,p,q) in the replay use l=y/4 and the cell (U p/q,lV q/p); its product remains lN. Take U=6144·2124·T+j, V=6144T+1 and the original rail-dependent j. The nontrivial denominators q impose q|U and the numerators p impose p|V. All eight primes are distinct and coprime to the two linear coefficients, so these are just eight independent CRT conditions on T. The progression modulus is 51983732264568373; starting residues for the plus and minus rails are in the replay. Each p/q is strictly between l/2124 and 1, so these alternative cells sit inside the same square for all sufficiently large T. For each repeated product the first coordinate is different; the unshifted cells also have distinct products across slopes.

At the exact product lN the lower parity is floor(y/a_i) mod 2. The upper parity is its opposite exactly for a_i|y. The resulting twenty words have minimum distance three; nearest-word decoding corrects one wrong physical bit. This recovers the baseline vector for free as a function of the decoded scale; it need not supply a read of each individual calibrated physical edge.

For comparison, the original one-cell-per-product template (U,lV), 1≤l≤2124, **needs exactly fifteen** even when augmented by no-flip reads. Charge weights (1,2,1,1,2,1,1,2,2,1). Every template row has charge at most three; each vertex still requires three separations, for charge 42. Equality at fourteen would use only price-three rows and must hit vertex 0 three times. There are just two such products hitting that vertex, 7544N/4 and 7708N/4. The fifteen-row witness in the replay uses distinct products (even without new CRT constraints). The exact distinct-product optimum among *all* cells of the square is left at 14–15. This explains why a grouped center price can matter when selection and calibration are coupled, but does not yet transfer a number to the different widened 30-wrap center stock.

## Exact replay (Node.js)

```js
const a=[164,184,84,124,94,144,104,129,59,64];
const hit=(y,i)=>Number(y%a[i]===0);
const cut=(lo,hi)=>Math.max(...Array.from({length:hi-lo+1},(_,i)=>
  a.reduce((s,_,j)=>s+(j===5?0:hit(i+lo,j)),0)));
if(cut(1,8555)!==2)throw Error('cut');
const B=[[6768,1,1],[7316,1,1],[7316,101,103],[7316,107,109],[7488,1,1],[7488,137,139],[7544,1,1],[7708,1,1],[7708,149,151],[8256,1,1],[3612,1,1],[7224,1,1],[3864,1,1],[2392,1,1]];
// A distinct-product witness, with all entries below the original max slope:
const Y=[3312,5084,3776,3612,6192,6016,6136,7316,7224,4784,1984,2392,3444,7708,6768];
const dist=(w,v)=>w.reduce((s,b,i)=>s+(b^v[i]),0);
function check(words,n){
 if(words.length!==20||words.some(w=>w.length!==n))throw Error('shape');
 for(let u=0;u<20;u++)for(let v=0;v<u;v++)
  if(dist(words[u],words[v])<3)throw Error('distance');
}
check(Array.from({length:20},(_,i)=>B.map(([y])=>
  (Math.floor(y/a[i%10])&1)^Number(i>=10&&hit(y,i%10)))),14);
const w=[1,2,1,1,2,1,1,2,2,1];
let eligible0=[];
for(let y=4;y<=8496;y+=4){
 const k=w.reduce((s,v,i)=>s+v*hit(y,i),0);
 if(k>3)throw Error('row price');
 if(k===3&&hit(y,0))eligible0.push(y);
}
if(eligible0.join()!=='7544,7708')throw Error('vertex zero');
const yy=Y.map(y=>Array.from({length:20},(_,i)=>
 (Math.floor(y/a[i%10])&1)^Number(i>=10&&hit(y,i%10))));
check(Array.from({length:20},(_,i)=>yy.map(row=>row[i])),15);
for(const [r,j,T] of [[297n,4915n,24864498369901650n],[1227n,1229n,37120120819505380n]]){
 const ell=2124n,U=6144n*ell*T+j,V=6144n*T+1n,N=U*V;
 const m=a.map(v=>BigInt(v)).map(v=>(v*N-(v*j-4n*r+6144n)%6144n)/4n);
 const R=U>ell*(V+1n)?U:ell*(V+1n);
 const X=B.map(([y,p,q])=>{
   const l=BigInt(y)/4n,f=BigInt(p),g=BigInt(q);
   if(U%g||V%f)throw Error('CRT');
   return [U/g*f,l*V/f*g];});
 if(X.some(t=>t.some(x=>x<1n||x>R))||new Set(X.map(t=>t.join())).size!==14||
    R*R>=145n*m[8]||R>=m[8]||m.some(v=>v%1536n!==r))
   throw Error('physical square');
 check([...m,...m.map(v=>v+12n)].map(v=>X.map(([x,y])=>Number(x*y/v%2n))),14);
}
```
