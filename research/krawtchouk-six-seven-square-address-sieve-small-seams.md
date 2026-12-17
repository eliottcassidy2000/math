# Actual squared shell addresses strengthen the two cubic seams

The [factor-prime cubic test](https://github.com/eliottcassidy2000/math/commit/289fdf9945a6414312e24fd71b6f96586c5b8bae) needs a cubic root at each prime factor of m−6 or m−14. Keeping the actual address conditions (u±v)^2=H±2Z yields explicit vetoes even when the cubic has roots. In the table, each root fails at least one of d+3X and d−X being a square (zero is allowed), with d=28 or 112 respectively:
```
 a    p    first cubic roots   second cubic roots
 6   11        9                    none
 6   13        2                    4,7
 6   17        5,14                 1
 6   23        8                    none
 6   29        19                   none
 6   31        30                   26
 6   37        32                   none
14   13        1                    none
14   31        29                   21
14   53        none                 42
```
For example, modulo 11 the first cubic at m=6 gives X=9, leading to squares 0 and 8, and 8 is not a square. Thus every exceptional triangular index t must avoid t≡4,−3 mod 11 even though the coarse Frobenius condition passes. At 13 the two rows together ban four distinct t classes: {4,10} from m=6 and {2,12} from m=14. Every listed prime for m=14 splits 113, so those vetoes also remove two actual classes per prime.

Replay:
```js
const table=[[6,11,[9],[]],[6,13,[2],[4,7]],[6,17,[5,14],[1]],
 [6,23,[8],[]],[6,29,[19],[]],[6,31,[30],[26]],[6,37,[32],[]],
 [14,13,[1],[]],[14,31,[29],[21]],[14,53,[],[42]]];
for(const [a,p,...expected] of table){
 const d=a===6?28:112, M=x=>(x%p+p)%p, V=Array.from({length:p},(_,i)=>i);
 const F=a===6?[[-16,-72,720],[-28,72,720]]:[[-4,-432,25200],[-112,432,25200]];
 const R=F.map(([b,c,e])=>V.filter(x=>!M(((x+b)*x+c)*x+e)));
 const Q=new Set(V.map(x=>M(x*x)));
 if(JSON.stringify(R)!==JSON.stringify(expected)||R.flat().some(x=>Q.has(M(d+3*x))&&Q.has(M(d-x))))throw Error([a,p]);
 if(V.filter(t=>M(t*(t-1)-2*a)===0).length!==2)throw Error("triangular classes");
}
```
Overlaps between these constraints and other local tests must still be intersected at the same prime before multiplying any CRT fractions. These are individually checked restrictions, not a new sieve dimension or a maximum exception bound.
