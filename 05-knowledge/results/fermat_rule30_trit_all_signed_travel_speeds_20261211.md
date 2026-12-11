# The Rule 30 trit map has nonzero traveling waves at exactly the signed shifts \(|k|\ge2\)

Session 290, 2026-12-11. The [reciprocal stabilizer atlas](https://github.com/eliottcassidy2000/math/blob/e07b67eb1ba81c76c1eef1c4fa11b863dcc6944b/05-knowledge/results/fermat_rule30_trit_screw_stabilizer_reciprocity_20261211.md) fixed the temporal period and read the spatial drift. This note fixes the drift and allows every width, including doubly infinite spatial tapes. In the convention \((Sw)_i=w_{i+1}\), a signed-\(k\) wave obeys \(Tw=S^kw\); we use the shift of the coordinate index, not the opposite sign of the apparent motion.

For the trit update \(F(a,b)=((a\ne0)\mathbin{\mathsf{XOR}}(b=2))\,?\,2:(a=2)\), the wave condition is
\[
w_{i+k}=F(w_i,w_{i+1}).
\]

**Theorem.** Every bi-infinite solution at a fixed signed shift is spatially periodic. There are nonzero waves exactly for \(|k|\ge2\). At each fixed such \(k\), their full list of primitive spatial necklaces is the list of nonzero cycles of a finite deterministic shift register. In both signs there are examples of unbounded least spatial width and temporal period as \(k\) varies. No nonzero *finitely supported* trit row can return to a translate of itself at any positive time.

## Register and exact existence proof

If \(k\ge2\), read left to right and keep \(k\) trits. The first two determine the next appended trit by \(F\). If \(k\le-1\), read right to left and keep \(1-k\) trits; the first two in reversed reading order determine the next appended trit by \(F\) with its two arguments swapped. A trajectory indexed by all of \(\mathbb Z\) in a finite functional graph must lie on a cycle: a sufficiently long history contains a repeated state, after which the forward history is already cyclic. Conversely any register cycle yields a wave. The primitive spatial period equals its cycle length, since the register state is determined by a contiguous block of the emitted word. Reversal in the negative case merely restores the usual order of sites. In a ring of width \(n\), the contribution of a register cycle of length \(d\) is \(d\) labeled waves if \(d\mid n\), and zero otherwise. The least temporal period is \(d/\gcd(d,k)\).

For \(k\ge2\), a predecessor of the all-zero register must start with \(a,0\) and then zeros. As \(F(a,0)=0\) only for \(a=0\), the zero state has only itself as predecessor. Thus every nonzero state eventually lies on a nonzero cycle. For \(k\le-2\), the register has at least three trits. The entire basin of zero consists of exactly three states:
\[
(0,0,0,\ldots),\quad (1,0,0,\ldots),\quad (2,1,0,\ldots).
\]
Indeed the last state would have a predecessor beginning \((b,2,1,\ldots)\) with appended \(F(2,b)=0\), which is impossible. The other predecessor tests follow by checking \(F(0,b)\) and \(F(1,b)\). Consequently a nonzero cycle again exists.

For \(k=0\) the equation \(F(a,b)=a\) excludes trit 1 and forces \(b\ne2\); for \(k=1\) the equation \(F(a,b)=b\) excludes trit 1 and forces \(a=0\). For \(k=-1\), put \(x_i=[w_i=2]\), \(y_i=[w_i\ne0]\); the rule gives \(y_i=x_i\lor x_{i+1}\) and \(x_{i-1}=x_i\land\neg x_{i+1}\). A 1 at site \(j\) then forces \(x_{j+1}=1,x_{j+2}=0\), but the 1 at \(j+1\) forces \(x_{j+2}=1\). Thus only zero remains.

For any \(M\), choose \(k\) of either sign with \(|k|\ge2\) divisible by \(\operatorname{lcm}(1,\ldots,M)\). Every wave of least width at most \(M\) would then satisfy \(Tw=w\), so the nonzero waves supplied by the theorem have width \(d>M\). These also have unbounded least temporal period \(t\): the [binary transpose](https://github.com/eliottcassidy2000/math/blob/95e7651d7c0e7fd6a55f6239949cca172264d975/05-knowledge/results/fermat_rule30_trit_binary_spacetime_transpose_20261211.md) realizes their pure spatial period \(d\) as a cycle of a \(2^t\)-state map, forcing \(d\le2^t\).

## Finite rows have a front, not a wave

For any nonzero finite row, its rightmost occupied site is fixed forever because \(F(1,0)=F(2,0)=2\). While the leftmost occupied site is 1, nothing is born to its left, and the trit at that site either becomes 2 or disappears. Until the leftmost occupied site is a 2, it must therefore keep moving to the right, strictly. Within at most the original support width, the leftmost occupied site is 2. At that point a 2 is born one step to its left every tick by \(F(0,2)=2\). Thus the trit cone eventually has one vertical edge and one unit-speed edge. A translate could not change its right edge, and a periodic finite row could not keep moving its left edge. This explains why the spatially periodic waves do not describe finite trit seeds, let alone ordinary binary Rule 30 seed columns.

## Exact catalog for \(-13\le k\le13\)

Each listed entry is a nonzero primitive spatial necklace. Repeated widths correspond to distinct necklaces. The all-zero state is omitted throughout.

| Signed shift \(k\) | Primitive widths, with multiplicities |
|---:|:---|
| -13 | 5, 17, 47, 247 |
| -12 | 43, 2504 |
| -11 | 14, 31, 248, 487, 756 |
| -10 | 8, 905 |
| -9 | 113 |
| -8 | 5, 65, 134 |
| -7 | 91 |
| -6 | 38, 105 |
| -5 | 29 |
| -4 | 45 |
| -3 | 5 |
| -2 | 8 |
| -1 | none |
| 0 | none |
| 1 | none |
| 2 | 5 |
| 3 | 14 |
| 4 | 17 |
| 5 | 34 |
| 6 | 8, 85 |
| 7 | 5, 58, 58 |
| 8 | 86, 125 |
| 9 | 128 |
| 10 | 42, 101 |
| 11 | 36, 137 |
| 12 | 5, 101, 148 |
| 13 | 191, 457, 1066 |

In particular the \(k=7\) row contains *two* inequivalent width-58 waves, both of exact temporal period 58. They have the same entire marked stabilizer \(\langle(58,0),(-7,1)\rangle\) but are not related by a space-time translation. Here are their primitive motifs:
~~~text
1112022220221112212220120112002020202222222111111222222011
1202022022221221112012220200112220020112022020221222212011
~~~
On traveling waves with the same shift, time translation is already a spatial rotation. Thus checking these motifs are not rotations proves inequivalence. This breaks the one-joint-orbit-per-least-period-pair observation from the catalog through temporal period 27, without relying on a width-58 binary state scan.

## Exact replay

The computation visits each shift-register state once at entry; direct checks verify 73 extracted motifs including zero, 216 width/shift counts, 12 zero basins, and the two nonconjugate width-58 witnesses.

~~~js
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
function signed(k){
 if(k===0||k===1)return [[1,"0"]];
 const width=k>=2?k:1-k,N=3**width,H=N/3;
 const next=x=>{
  const a=x%3,b=Math.floor(x/3)%3,v=k>0?f(a,b):f(b,a);
  return Math.floor(x/3)+H*v;
 };
 const seen=new Uint8Array(N),P=[];
 for(let x=0;x<N;x++){
  if(seen[x])continue;
  let y=x;while(!seen[y]){seen[y]=1;y=next(y);}
  if(seen[y]===1){
   const out=[];let z=y;
   do{out.push(z%3);z=next(z);}while(z!==y);
   if(k<0)out.reverse();
   P.push([out.length,out.join("")]);
  }
  y=x;while(seen[y]===1){seen[y]=2;y=next(y);}
 }
 return P.sort((a,b)=>a[0]-b[0]);
}
const mod=(k,n)=>(k%n+n)%n, gcd=(a,b)=>b?gcd(b,a%b):a;
const words=Array.from({length:27},(_,i)=>signed(i-13));
let motifChecks=0, ringChecks=0,zeroChecks=0;
for(let k=-13;k<=13;k++){
 const atlas=words[k+13];
 for(const [n,w] of atlas){
  if(n!==w.length||[...w].some((a,i)=>f(+a,+w[(i+1)%n])!==+w[mod(i+k,n)]))throw Error("motif law");
  for(let j=1;j<n;j++)if(w===w.slice(j)+w.slice(0,j))throw Error("not primitive");
  motifChecks++;
 }
 for(let n=1;n<=8;n++){
  let c=0;
  for(let x=0;x<3**n;x++){
   let u=x,W=Array.from({length:n},()=>{const v=u%3;u=Math.floor(u/3);return v;});
   c+=+W.every((a,i)=>f(a,W[(i+1)%n])===W[mod(i+k,n)]);
  }
  if(c!==atlas.reduce((a,[d])=>a+(n%d?0:d),0))throw Error("ring count");
  ringChecks++;
 }
 if(Math.abs(k)>=2&&Math.abs(k)<=7){
  const h=k>=2?k:1-k,N=3**h,H=N/3,zero=new Set([0]);
  const G=x=>Math.floor(x/3)+H*(k>=2?f(x%3,Math.floor(x/3)%3):f(Math.floor(x/3)%3,x%3));
  let old=0;while(old!==zero.size){old=zero.size;for(let x=0;x<N;x++)if(zero.has(G(x)))zero.add(x);}
  if(zero.size!==(k>0?1:3))throw Error("zero basin");
  zeroChecks++;
 }
}
const W=words[20].filter(([n])=>n===58).map(x=>x[1]);
if(W.length!==2||(W[0]+W[0]).includes(W[1])||gcd(58,7)!==1)throw Error("counterexample");
console.log({motifChecks,ringChecks,zeroChecks,W});
~~~
