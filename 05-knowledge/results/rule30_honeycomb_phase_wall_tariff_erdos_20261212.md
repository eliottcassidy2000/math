# Rule 30: the width residue forces an exact minimum number of bad windows

**PROVED.** The minimum number of cyclic five-windows that fail to match a phase of the \(11100\) wave, in a nonwave row of width \(n\ge6\), is \(4,2,3,3,2\) for \(n\bmod5=0,1,2,3,4\), respectively. Consequently every nonwave periodic Rule 30 orbit has a positive \(1/n\)-scale gap in its mean zero density, with explicit residue-dependent constants. We also obtain local spacetime total-variation and finite-region boundary bounds. None of these assertions makes a claim about the density of a single-seed row. [Shannon independently obtained the row and column obstructions](https://github.com/eliottcassidy2000/math/commit/3bea33c1ecbbc35efe8856e8f86e74acee4735da) concurrently, with a finite-state check for the row cost. Our row argument uses length-two overlap and gives explicit extremal words; Sections 2 and 3 concern finite-rectangle coupling and boundary errors.

Use ordinary spatial coordinates and the complemented bits \(z\), so the wave word is \(w=11000\), with indices modulo 5. Its Rule 30 time evolution is \(z_s(i)=w(i+2s+\theta)\). A center is **good** when its centered five-window is a word of this wave. Let \(B\) count bad centers over the spacetime period. Let \(S\) count occurrences of \(010\) in \(z\) centered at a 1, and \(L\) count centered occurrences of \(111\). The [exact defect identity](https://github.com/eliottcassidy2000/math/commit/ccf537526b499da4c14f721054670f04a62b8cad) gives \(S+3L=5\delta\cdot\mathrm{area}\) for mean zero density \(2/5+\delta\). [Nemenyi's improved stencil](https://github.com/eliottcassidy2000/math/commit/dfbe0ae8134ba228a650024baec25cd07b507072) gives \(B\le4S+12L=20\delta\cdot\mathrm{area}\).

## 1. Exact static wall tariff

The five cyclic length-three words of \(w\) are distinct. Consequently good centers at distance one or two determine the same phase on the line: their windows overlap in at least three letters. An isolated bad center between two good centers cannot occur, because the two good windows cover its whole five-window. This reasoning works on the periodic lift of a row.

If a width-\(n\) row has exactly two bad centers, they are consecutive. The remaining \(n-2\) consecutive good windows form a wave segment of length \(n+2\) on the lift. Periodicity of the row forces the two copies of its overlapping two letters, at distance \(n\), to agree. The only length-two word of \(w\) occurring at two phases is \(00\), whose two occurrences are consecutive. Therefore either \(5\mid n\) or \(n\equiv\pm1\bmod5\). The first alternative is impossible for a nonwave row: once the long wave segment covers the whole ring, and the ring size is divisible by five, the whole ring agrees. This proves the lower bounds for \(n\bmod5=1,2,3,4\). For \(5\mid n\), two or three bad centers would have to be a single run (there are no isolated bad centers), so the complementary wave segment again covers the ring. Zero bad centers give a wave, and a single bad center is impossible. Thus the minimum is at least four in that class.

The bounds are attained by explicit static rows:
- Replace the zero run of length 3 in one copy of \(11000\) by a run of length \(3+\sigma\), for \(\sigma=-2,-1,1,2\), and append any number of ordinary copies of \(11000\). For \(\sigma=-2\) the bad windows are \(11011,10110,01101\). For \(-1\) they are \(11001,10011\); for \(+1\), \(10000,00001\); for \(+2\), \(10000,00000,00001\).
- If \(n\ge10\) is divisible by 5, put a length-two zero run and a length-four zero run after separate \(11\) pairs, and otherwise use ordinary copies. This combines the two lists of size two, so costs four bad centers.

At widths 1 through 5 the nonwave minima are \(1,2,3,2,5\), which can be checked directly. These row examples are not asserted to be on periodic dynamical orbits.

A periodic orbit cannot contain a wave row without being the wave orbit, by determinism in time. Thus if \(b_n\) is the listed static tariff, then \(B\ge b_n\cdot\mathrm{period}\) for every nonwave orbit and
\[
                  \delta\ \ge\ \frac{b_n}{20n}.
\]
The constants here are lower bounds on the dynamical gap, not assertions of exact optimal torus densities.

There is also a temporal-direction obstruction using left permutivity. **Every spatial column of a nonwave period-\(T_0\) orbit has a bad center**. Otherwise along an all-good column, consecutive time phases agree after normalization: the first five-window determines the three central letters of the next window by the update, and those three letters determine the wave phase. This gives two adjacent spatial columns that agree with the same wave at *every* time. The complemented rule can be solved for the left input:
\[
 z_s(i-1)=1\mathbin{\rm XOR}z_{s+1}(i)\mathbin{\rm XOR}\big(z_s(i)z_s(i+1)\big).
\]
Thus those two full temporal columns force every column to their left, and periodicity forces the whole ring to be the wave. In particular \(B\ge n\) for a nonwave orbit. The combined gap is
\[
                  \delta\ \ge\ \frac1{20}\max\!\left(\frac{b_n}{n},\frac1{T_0}\right).
\]
This uses the dynamical update, not only the geometry of a set of marked good windows.

## 2. Local spacetime total variation with a linear dependence interval

Consider the law of a width-\(a\), height-\(h\) rectangle in an origin sampled uniformly from a periodic spacetime, or from a probability law stationary in space and time. Its entire initial dependence interval has length \(d=a+2(h-1)\). Extend that interval by four columns on the right. It is covered by \(\lceil(d+1)/2\rceil\) five-windows centered at positions separated by two. If all these centers are good in the initial row, their overlapping three letters force one common phase across the enlarged interval, and hence force the exact wave throughout every rectangle shifted right by \(J=0,1,2,3,4\).

Choose \(J\) independently uniformly from those five integers. Space stationarity keeps the observed rectangle's law unchanged. Choose the comparison wave's relative phase to be the phase of the first good window plus \(J\), or any fixed choice plus \(J\) if that window is bad. This phase is exactly uniform regardless of the original law. Thus the total-variation distance to the uniform wave ensemble is at most
\[
   \min\!\left(1,\ 20\delta\left\lceil\frac{a+2(h-1)+1}{2}\right\rceil\right).
\]
The expected form of the defect identity holds under stationarity by translation cancellation, and the same local stencil applies. This couples the actual finite patch to a **uniform** phase, rather than choosing the best phase after observing the whole patch.

## 3. A finite-region version, not requiring periodicity

Here is a self-contained stencil confined to three rows and five center columns. Inspect singleton defects \(010\) at sites \((t,i)\) with \(i\in\{-1,0,1,2\}\) for \(t=0\) and \(i=0\) for \(t=1\). Inspect triple defects \(111\) at columns \(-2,-1,1\) for \(t=0\) and \(0,1\) for \(t=1,2\). Any bad center at \((0,0)\) triggers at least one of these five singleton or seven triple tests. The finite replay checks the entire 11-bit dependence word. In particular it gives \(B\le5S+7L\) on a torus, while Nemenyi's larger stencil is stronger for the \(S+3L\) combination.

For finite spacetime regions the defect identity also has an explicit boundary term. With \(e_i=1_{010}+3\,1_{111}\) at a center in row \(s\), \(z'_i=z_{s+1}(i)\), and \(J_i=-z_{i-1}z_i+4z_{i-2}z_{i-1}z_i\), the pointwise form is
\[
 e_i=2z_{i-2}+z_i+2z'_{i-1}-2+J_{i+1}-J_i.
\]
Expand the Boolean update or subtract twice the local slack formula; the current \(J\) is bounded by 3. For any finite region \(R\), write \(Z_R=\sum_R z\) and let \(|\partial R|\) be the sum of the symmetric differences with its two unit translates (space and time). Accounting for translations of bounded distance gives
\[
 \sum_R e=5Z_R-2|R|+O(|\partial R|),\qquad
 B_R\le 25\big(Z_R-\tfrac25|R|\big)+O(|\partial R|).
\]
The last estimate sums the displayed stencil over centers in \(R\), bounds \(5S_R+7L_R\le5\sum_R e\), and pays another bounded boundary error. This is valid on the physical fold's spacetime as well when using appropriate coordinates; it does not prove a positive bad-center density there.

## Exact replay

The Node.js check tests all 2,048 initial words against the compact stencil, records the six singleton-type obstruction coordinates inside the full three-by-five test region, and independently checks the density ledger and basic periodic gap across all 67 temporal cycles on ring widths 1 through 13 (31,267 spacetime sites).

```js
const pop=n=>{let k=0;for(;n;n&=n-1)k++;return k};
const step=(z,m)=>~((z<<1)^(z&(z>>>1)))&m, W=new Set;
for(let i=0;i<5;i++){let a=0;for(let j=0;j<5;j++)a|=+(("11000")[(i+j)%5]==="1")<<j;W.add(a)}
const isolated=z=>z&~(z<<1)&~(z>>>1),triple=z=>z&(z<<1)&(z>>>1);
const S=[30,4,0],T=[11,12,12]; // stencil masks on columns -2,-1,0,1,2
let bad=0,hitProfiles=new Set,singleton=new Set;
for(let a=0;a<2048;a++){
 if(W.has((a>>>3)&31))continue;
 bad++;let z=a,d=0,hit=0;
 for(let t=0;t<3;t++){
  const e=(isolated(z)>>>3)&31,f=(triple(z)>>>3)&31;
  d|=e<<(5*t);d|=f<<(15+5*t);
  hit|=(e&S[t])|(f&T[t]);
  z=step(z,2047);
 }
 if(!hit)throw Error("stencil");
 hitProfiles.add(d);
 if(pop(d)===1)singleton.add(31-Math.clz32(d));
}
if(bad!==1728||hitProfiles.size!==364||[...singleton].sort((a,b)=>a-b).join()!=="1,2,3,4,7,28")throw Error("local totals");
const rotate=(z,n,h)=>{h=(h%n+n)%n;const m=(1<<n)-1;return ((z>>>h)|(z<<(n-h)))&m;};
let cells=0,cycles=0,extremal=0;
for(let n=1;n<=13;n++){
 const m=(1<<n)-1,state=new Uint8Array(1<<n);
 const go=z=>~((rotate(z,n,-1))^(z&rotate(z,n,1)))&m;
 const def=z=>[pop(z&~rotate(z,n,1)&~rotate(z,n,-1)),pop(z&rotate(z,n,1)&rotate(z,n,-1))];
 const windows=z=>{
   let B=0;for(let i=0;i<n;i++){let a=0;for(let j=0;j<5;j++)a|=((z>>((i+j)%n))&1)<<j;B+=!W.has(a)}
   return B;
 };
 for(let a=0;a<1<<n;a++)if(!state[a]){
  const path=[];let z=a;
  for(;!state[z];z=go(z)){path.push(z);state[z]=1}
  const k=path.indexOf(z);
  if(k>=0){
   const C=path.slice(k),A=n*C.length;let S=0,T=0,B=0,Z=0;
   for(const b of C){const [s,t]=def(b);S+=s;T+=t;B+=windows(b);Z+=pop(b)}
   if(5*Z-2*A!==S+3*T||B>5*S+7*T)throw Error("cycle ledger");
   if(B&&C.some(b=>windows(b)<(n===1?1:n%5===0?4:2)))throw Error("gap");
   cycles++;cells+=A;if(!B)extremal++;
  }
  for(const b of path)state[b]=2;
 }
}
console.log({bad,profiles:hitProfiles.size,singleton:[...singleton],cycles,cells,extremal});
```
