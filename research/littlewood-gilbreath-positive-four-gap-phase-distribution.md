# Exact phase distribution for the positive four-gap plateau

The [next-prime phase law](https://github.com/eliottcassidy2000/math/blob/ed5a6a7fcf96b11d3e2dffbef83a00a8f2ff5c00/research/heraclitus-gilbreath-positive-four-gap-exact-next-prime-phase.md) gives a maximum of 3p−4 usable half-gaps. Which phases actually come close? For each odd p fix the advance parameter t≠0 modulo p. Count the p² choices of the other two independent residues h,a, with b=t−2h−a modulo p. Their ordinary positive representatives can be enlarged to meet the high-plateau inequalities. This is an exact residue census, not a model of actual prime gaps.

Anchor the first forbidden hit f_0=0 on the 4p-clock. The two free residues f_1 and f_2 modulo p are independent: the first depends invertibly on h and the second on a in the cited law. The fourth hit follows from f_1+f_3−f_2=2p mod 4p. Each hit has its own phase mod 4. Let G be the largest cyclic hit separation; the usable half-gap length is G−2.

Here is the complete distribution:
```
G=p                        : 1 phase
G=p+2j,  1<=j<=(p−1)/2   : 4j phases
G=4p−(p+2j), same j       : 4j phases.
```
In particular the mean usable length is **2p−2−1/p**, and only four phases attain 3p−4. More generally the number within s of the maximum is 4 binom(floor(s/2)+2,2) for 0<=s<p−2. In the limit G/p has the symmetric triangular distribution on [1,3], with half its density weight on each side of the peak at 2.

## Alternating hit parities

If hit parities alternate cyclically, the hit labels in sorted order are either (0,1,2,3) or (0,3,2,1). Write the four cyclic distances as x,y,z,w. The half-period law forces x+z=y+w=2p. In the two orders all four gaps are 1 mod 4 or 3 mod 4, respectively. Thus if G<=p+2j, x and y are chosen independently among the integers in [p−2j,p+2j] of the relevant residue. There are 2j+1 odd integers there, split into j and j+1 between the two residues. The resulting cumulative count is j²+(j+1)², so the exact count of the first layer is one and each subsequent increment is 4j.

## Consecutive hit parities

If hit parities are grouped instead, the difference between the two gaps crossing the parity groups is ±2p by the same half-period law. This gives a unique gap G>2p. Rotate just after that gap, translating hit labels cyclically as well, so the new first hit has label zero. With leftmost position fixed, write the odd hits x<y and the second even hit z. The short occupied arc has length below 2p; the half-period law becomes x+y−z=2p exactly. Because the odds have opposite mod-four residues, write y−x=2(2j+1), j>=0. Then necessarily
```
z=2+4w, y=p+2+2j+2w, w>=0.
```
Conversely all such pairs j,w with y<2p give the required distinct hits and their labels. The deficit of G from 3p−2 is 2(j+w). There are j+w+1 choices at that deficit. There are four possibilities for the original phase of the first hit after the long gap (cyclic phase rotation is a bijection of the normal form), giving the other half of the displayed count.

The formulas show why a sharp cutoff doesn't by itself suggest typical behavior. More importantly, when comparing prime wheels one has to keep the same marked rotation when composing phases; this census does not assert a prime realization.

```js
const mod=(x,m)=>(x%m+m)%m;
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47]){
 const lifts=Array.from({length:4},(_,i)=>Array.from({length:p},(_,v)=>Array.from({length:p},(_,j)=>4*j+i).find(x=>x%p===v)));
 const hist=Array(4*p).fill(0);
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  const y=lifts[1][a],z=lifts[2][b],w=mod(2*p+z-y,4*p);
  const f=[0,y,z,w].sort((x,y)=>x-y);
  const G=Math.max(...f.map((x,i)=>(f[i+1]??4*p)-x));hist[G]++;
 }
 for(let s=0;s<p-2;s++){
  const K=Math.floor(s/2);if(hist.slice(3*p-2-s).reduce((x,y)=>x+y,0)!==2*(K+1)*(K+2))throw Error('tail');
 }
}
```
