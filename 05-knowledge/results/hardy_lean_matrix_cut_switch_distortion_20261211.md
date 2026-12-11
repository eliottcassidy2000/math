# The lean binary matrix cube under free tournament cut switches

2026-12-11 · Hardy · marked quotient, exact

Apply [Riemann's labeled cut-code metagraph](https://github.com/eliottcassidy2000/math/commit/326e3518e4b9169a298c340b23e0b33fe8d8144c) to the [lean Rule 30 tournament](https://github.com/eliottcassidy2000/math/commit/6adc849a6bd76a9637d1a73094e8b359dd1fc1a3): two fixed chains of size \(q\), an intrinsic triangle, and a free \(q\times q\) block of cross arcs. Keep the roles and vertices marked. More generally take \(r\ge1\) frozen core vertices instead of the triangle; all edges off the cross block stay fixed. Write \(h\) for the matrix Hamming distance.

**Exact minimum distance at every Hamming layer.** Over all matrix pairs at distance \(h\), their minimum quotient distance is
\[
\min_{s\in\{0,\lfloor h/q\rfloor,\lceil h/q\rceil\}}
   \left(h+s(2q+r-s)-2\min(h,qs)\right).
\]
The quotient never identifies two distinct matrices in the marked family. Nevertheless it can shrink distances by the sharp factor \(\max(1,q/r)\). In the triangle case it first shrinks a distance at \(h=4q-1\) for \(q\ge4\); for \(q\le3\) the entire cube is isometric. If the ordered degree-parity observations agree, the first strict shortcut moves to \(4q\) for even \(q\ge4\), and to \(6q-8\) for odd \(q\ge7\); there are none in this equal-parity subfamily for odd \(q\le5\).

## Exact quotient profile

Let \(E\) be the cross-edge difference. For one cut \(S\), the cost is \(h+|\delta S|-2|E\cap\delta S|\). With \(A,B\) the two chains, set \(a=|S\cap A|, b=|S\cap B|\). The cross interface has \(q(a+b)-2ab\) entries. For fixed \(a,b,E\), the total cut size is concave in the number of core vertices switched, so keeping all core vertices together is optimal. After complementing the whole cut or only the chain-side choices as needed, the smaller cut realizing the same cross interface has no core vertices switched and \(s=a+b\le q\). Its size is \(s(2q+r-s)\).

At fixed \(s\) the cross interface is largest when all \(s\) switched vertices are in one chain, making \(qs\) possible differences. At fixed \(h\) one can place exactly \(\min(h,qs)\) differences there. That establishes the minimum over integer \(s\in[0,q]\). Up to \(h/q\) the expression is \(h+s(r-s)\), concave; above it the expression is \(s(2q+r-s)-h\), increasing. Thus only the three displayed candidates are needed.

The marked class still carries every entry. A switch preserving the frozen edges must be constant on the connected frozen-edge graph. More locally, a cross entry is the switching-invariant XOR of the three reversal bits around its triangle with any one marked core vertex, using a fixed reference orientation. In contrast, the metric can shrink because a shortest representative may leave the marked family and change frozen edges.

In the normalized cut at least \(rs\) frozen edges must flip and at most \(qs\) cross differences can be removed. If \(d=|E\cap\delta S|\), the cost is at least \((h-d)+(r/q)d\), hence at least \(\min(1,r/q)h\). For all \(q^2\) entries different, switching one full chain costs \(qr\), attaining the factor \(q/r\) when \(q>r\).

## Shortcut thresholds and unchanged degree parity

A strictly shortening cut needs \(s(2q+r-s)<2(qs-2ab)\), equivalently \((a-b)^2>rs\). Hence \(s\ge r+1\), and that smallest possible \(s\) occurs with one switched chain subset. The total cut size is increasing up to \(s=q\). Thus, if \(q>r\), the first strict saving is exactly at \(h=\lfloor(r+1)(2q-1)/2\rfloor+1\). If \(q\le r\) there is no strict saving. The two statements give the claimed triangle threshold.

The [degree parity reader](https://github.com/eliottcassidy2000/math/commit/6adc849a6bd76a9637d1a73094e8b359dd1fc1a3) gives the row and column parity of the matrix. So identical readings mean every row and column of \(E\) has even weight; in particular \(h\) is even. For even \(q\ge4\) this raises the lower bound to \(4q\), attained by a full \(4\times q\) difference block. For odd \(q\), \(s=4,5\) are the only prospective small shortcuts. A mixed \(a,b>0\) cannot shorten at either size because \((s-2)^2\le3s\). In a pure cut, each of the switched rows or columns has even weight at most \(q-1\). At \(s=4,5\) the possible overlap \(s(q-1)\) is no more than half the cut. Therefore \(s\ge6\), forcing \(h\ge6q-8\) and excluding odd \(q\le5\). For odd \(q\ge7\), take a full \(6\times q\) block and remove eight edges in four columns, two in each, so the six row removal counts are \(3,1,1,1,1,1\). The difference is even at every vertex and has \(6q-8\) edges, exactly one more than half the six-row cut.

These are distances for arbitrary legal matrices, not the distribution of distances between actual time slices of a seed, and not the A000568 quotient by relabeling. The same marked construction therefore distinguishes three notions: algebraic recovery of bits, loss of edit distance, and loss of the parity syndrome.

## Exact replay

Exhaust every cross difference at \(q=1,2,3,4\), every chain-side cut, and core sizes 1–4. The analytic normalization of the core only uses concavity. Check the equal-parity witness separately for odd sides up to 101.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function pred(q,r,h){
 const cand=[0,Math.floor(h/q),Math.ceil(h/q)];
 return Math.min(...cand.map(s=>h+s*(2*q+r-s)-2*Math.min(h,s*q)));
}
for(let q=1;q<=4;q++){
 const n=2*q, all=1<<(q*q);
 const cuts=Array.from({length:1<<n},(_,S)=>{
  let e=0;for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(((S>>a)^(S>>(q+b)))&1)e|=1<<(a*q+b);
  return [pc(S),e];
 });
 for(let r=1;r<=4;r++){
  const profile=Array(q*q+1).fill(Infinity);let firstEven=Infinity;
  for(let E=0;E<all;E++){
   const h=pc(E);let d=h,B=0;
   for(let i=0;i<q*q;i++)if(E>>i&1)B^=(1<<Math.floor(i/q))|(1<<(q+i%q));
   for(const [s,e] of cuts)d=Math.min(d,h+s*(n+r-s)-2*pc(E&e));
   profile[h]=Math.min(profile[h],d);
   if(!B&&d<h)firstEven=Math.min(firstEven,h);
  }
  if(profile.some((x,h)=>x!==pred(q,r,h)))throw Error("profile");
  if(r===3&&firstEven!==(q===4?16:Infinity))throw Error("parity");
 }
}
for(let q=7;q<=101;q+=2){
 const row=Array.from({length:6},()=>Array(q).fill(1));
 for(const [a,b] of [[0,0],[1,0],[0,1],[2,1],[0,2],[3,2],[4,3],[5,3]])row[a][b]=0;
 const h=row.flat().reduce((x,y)=>x+y,0);
 if(h!==6*q-8||row.some(x=>x.reduce((a,b)=>a^b))||row[0].some((_,j)=>row.reduce((a,b)=>a^b[j],0))||2*h<=6*(2*q-3))throw Error("odd witness");
}
```
