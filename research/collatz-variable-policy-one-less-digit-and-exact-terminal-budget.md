# One less digit and a cheaper exact finish for the 13/6 inverse policy

The [variable-length negative-tree policy](https://github.com/eliottcassidy2000/math/blob/8928774afdb8d83ffb75d343017621b3811dfb88/research/collatz-negative-tree-variable-length-thirteen-sixths-policy.md) uses 23 known ternary digits and stops within 22 odd inversions; allowing overshoot in the final block gives (13h+283)/6. Changing only the two-sheet credit from 10 to **9** on the class 2 mod 3 suffices with **22 digits**, and each block now stops within **21 odd moves**. An exact-horizon finisher gives, from the named negative root −2,
```
any terminal unit:          L(h) ≤ floor((13h+28)/6)
either prescribed sheet:    L(h) ≤ floor((13h+35)/6), h≥1.
```
The terminal mark in the second line is the **actual magnitude modulo 3**, not a mod-19 or Pell root phase. In the exact-reserve first-spill application the uncharged sheet can therefore be required without paying an additional even gate. The slope 13/6 is unchanged; neither bound prices arbitrary terminal phases or proves that the slope at the fixed root is sharp.

## Sparse cover with the revised credit

Write φ(x)=0 if x≡1 mod 3 and φ(x)=9 if x≡2 mod 3. For each unit x a nonempty block uses 1≤j≤21 odd inversions, all legal and unit-ending. If the final magnitude is y and the block cost is E shortcuts, the verified inequality is
```
6E−13j ≤ φ(x)−φ(y).
```
With delays a≤10 and legal unit child u, the best terminal-adjusted score of a nonempty block of at most j odd inversions is min_a[6a−13+min(φ(u),G_(j−1)(u))]. For exact certification keep only uncovered classes and lift them one ternary digit. At depths 12 through 21 the uncovered counts are
```
16741,22623,30605,25706,28040,29137,1465,105,13,0.
```
This is an improved cover, not a universal lower bound on required lookahead.

## Stop the cheap blocks before the deadline

For the exact finisher, let F_r(x) be the minimax cost to run exactly r more odd inversions. Use 11 digits and delays a≤8. After choosing a, all three lifts of the next digit are allowed. For an unmarked unit let F_0=0. For a specified final sheet, take F_0=0 on that sheet and a large penalty (5000) on the other; every recorded result is far smaller than 5000, so the actual policy always meets the terminal sheet. The exact maxima of 6F_r(x)−13r−φ(x) over all unit states and the chosen reserve windows are:
```
terminal mark        r window        max excess
unit only             0..20              19
sheet 1               1..21              26
sheet 2               3..23              26
```
In each case run a cheap block only while the remaining depth exceeds the upper end R of its row. Because a block consumes at most 21 odd moves, the first time it fits leaves at least R−20 unless the initial depth was smaller. Thus for the first two rows the reserve is always in the displayed window, and for sheet 2 the two small exceptions h=1,2 can be handled directly: the exact finisher from magnitude 2 pays 4 and 7 respectively. If the bulk ends at x, its cumulative cost satisfies 6E_bulk−13j≤φ(2)−φ(x). The finisher pays at most its displayed excess plus φ(x), so the intermediate credit cancels, giving 9+19 or 9+26. No terminal block is truncated and no lift of the source is changed.

The [exact first-spill reserve](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md) distinguishes the charged terminal from the uncharged one. This is the same useful difference as in the [guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md): keep a real boundary read, do not spend an average score twice. The [sharp lookahead rates](https://github.com/eliottcassidy2000/math/blob/3f44de32c480eefaee350b5960229348e5856546/research/collatz-negative-shadow-sharp-eight-nine-ten-digit-rates.md) apply an adversary in the bulk; here the extra digits are needed only to find a bounded block, and the cheaper finisher is a separate short-horizon game.

## Integer replay

```js
const phi=x=>x%3===2?9:0, I=5000;
{
 const D=12,H=21,M=Array.from({length:H+2},(_,i)=>3**i);
 function comp(x,h,prev){
  let a=x%3===1?1:2,z=x*2**a%M[h+1],b=I;
  for(;a<=10;a+=2){
   const y=((z+1)/3)%M[h];
   if(y%3)b=Math.min(b,6*a-13+Math.min(phi(y),prev(y)));
   z=4*z%M[h+1];
  }
  return b;
 }
 let f=new Int16Array(3).fill(I);
 for(let h=1;h<=D;h++){
  const g=new Int16Array(M[h+1]);
  for(let x=1;x<g.length;x++)if(x%3)g[x]=comp(x,h,y=>f[y]);
  f=g;
 }
 let bad=[];for(let x=1;x<f.length;x++)if(x%3&&f[x]>phi(x))bad.push(x);
 const counts=[bad.length],memo=Array.from({length:H+1},()=>new Map());
 function G(h,x){if(h===D)return f[x];const m=memo[h];
  if(!m.has(x))m.set(x,comp(x,h,y=>G(h-1,y)));
  return m.get(x);
 }
 for(let h=D+1;h<=H;h++){
  const next=[];
  for(const x of bad)for(let j=0;j<3;j++){const y=x+j*M[h];if(G(h,y)>phi(y))next.push(y);}
  bad=next;counts.push(bad.length);
  for(let k=D+1;k<=h;k++)memo[k].clear();
 }
 if(counts.join()!=="16741,22623,30605,25706,28040,29137,1465,105,13,0")throw Error("cover");
}
{
 const p=3**11,q=p/3,S=Array.from({length:p},(_,i)=>i).filter(x=>x%3),A=[1];
 for(let a=1;a<=8;a++)A.push(2*A.at(-1)%p);
 const D=new Int32Array(S.length*8);D.fill(-1);
 for(let i=0;i<S.length;i++)for(let a=S[i]%3===1?1:2;a<=8;a+=2){
  const y=(A[a]*S[i]+1)%p/3;if(y%3)D[8*i+a-1]=y;
 }
 for(const [target,from,to,want] of [[0,0,20,19],[1,1,21,26],[2,3,23,26]]){
  let V=new Int32Array(p),W=V.slice(),M=new Int32Array(q),worst=0;
  if(target)for(const x of S)if(x%3!==target)V[x]=I;
  for(let h=1;h<=to;h++){
   for(let y=1;y<q;y++)M[y]=Math.max(V[y],V[y+q],V[y+2*q]);
   for(let i=0;i<S.length;i++){
    let b=I;for(let a=1;a<=8;a++){const y=D[8*i+a-1];if(y>=0)b=Math.min(b,a+M[y]);}
    const x=S[i];W[x]=b;
    if(h>=from)worst=Math.max(worst,6*b-13*h-phi(x));
   }
   [V,W]=[W,V];
   if(target===2&&((h===1&&V[2]!==4)||(h===2&&V[2]!==7)))throw Error("short suffix");
  }
  if(worst!==want)throw Error("exact finish");
 }
}
```
