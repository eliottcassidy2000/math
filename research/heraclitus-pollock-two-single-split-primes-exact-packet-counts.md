# The two-single-prime shell has exactly zero through four Pollock packets

The [sharp six-angle profile test](https://github.com/eliottcassidy2000/math/blob/1fcc68ce8865412330db6111014f6674d7008979/research/weil-pollock-hexagonal-27-boundary-sharp-six-half-allocations.md) distinguishes guaranteed repair from the unresolved-by-profile case: two distinct split primes each of exponent one in the even center a. This note completely counts the packets for that case at Q=27a² and gives the first center for each count. The count is for unordered quartets of four distinct **nonzero** tetrahedral terms in this chart only.

For a split prime p let b_p∈(0,30°) be the distance modulo 60° from zero of the angle of π_p/conj(π_p). Write b=min(b_p,b_q), c=max(b_p,b_q), and α=asin(1/√27). The number of packets is the number of entries of
```
[b, c, c−b, min(b+c,60°−b−c)]
```
strictly below α. In particular, **failure is equivalent to b≥α and c−b≥α**. Indeed the fourth angle is at least c−b: both b+c and 60°−b−c are, since c≤30°. Neither α boundary can arise from a nonzero integer representative on this shell: x=a would give y²=26a²/3.

## Exact count and minimal centers

| Packets | First pair of split primes | Smallest even center |
|---:|---|---:|
| 0 | 13, 19 | 494 |
| 1 | 7, 19 | 266 |
| 2 | 7, 13 | 182 |
| 3 | 37, 61 | 4514 |
| 4 | 61, 271 | 33062 |

The replay examines all 520 split-prime pairs with product at most 61·271. That proves the stated minima, not just examples for each count. Nonsplit factors cannot change the count and would only increase the center.

## Why every eligible angular class gives exactly one valid quartet

The factor allocations on the shell, relative to the pure vertical point (0,3a), have labels (i,j)∈{−1,0,1}². Nonassociate split factors make these nine classes distinct modulo 60°; only the zero label is vertical. After folding by conjugation the eight nonzero classes give four distances, exactly as displayed. Because α<30°, each eligible class gives a single first-quadrant pair up to sign and units. Strictly positive angles have y<3a, and the horizontal cut is exactly the strict α test.

Remove the nonsplit part of a (keeping one factor 2). In Eisenstein factorization, inert prime factors and the paired copies of the ramified prime from scaling a contribute only a rational scale up to units. Hence all representations scale from a₀=2pq. At the reduced center a₀≡2 mod 3. If the smaller index a₀−x were 1, the required identity would be 3y²=26a₀²+2a₀−1, impossible modulo 3 at a₀≡2. Nor can the smaller index 3a₀−y be 1: then x²=18a₀−3, which is 6 modulo 9 and not a square. Scaling preserves this nonzero property. A collision across the pairs would require y=2a±x. On the shell the only root of these equations with 0<x<a and y>0 which can satisfy the cuts is x/a=√6−3/2, irrational; the two within-pair collisions are already excluded. Finally, the pair of indices summing to 2a is determined by the unordered quartet: the index 3a+y>3a cannot belong to it, and two candidate pairs among the other three would imply equal indices. Thus angular classes are counted without overcounting distinct unordered quartets.

## Exact integer replay

No angle approximation is used in proving the numerical minima. Multiplication by π_p/conj(π_p) and by the six units is done in integer (x,y) coordinates; all operations are safe integers at the displayed finite bound.

```js
const limit=61*271,P=[];
for(let p=7;7*p<=limit;p+=6){
 let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}if(!ok)continue;
 let out=null;for(let y=1;3*y*y<=4*p;y++){
 const n=4*p-3*y*y,x=Math.floor(Math.sqrt(n));
 if(x*x===n&&x%2===y%2){out=[p,x*x-3*y*y,2*x*y];break;}
 }if(!out)throw Error("split basis");P.push(out);
}
function hit(P,Q){
 const a=2*P[0]*Q[0],S=new Set();
 for(const b of [-1,0,1])for(const c of [-1,0,1]){
 let x=0,y=3*a;for(const [[p,U,V],e] of [[P,b],[Q,c]])if(e){
   [x,y]=[(x*U-3*y*e*V)/(4*p),(y*U+x*e*V)/(4*p)];
   if(!Number.isInteger(x)||!Number.isInteger(y))throw Error("rotation");
 }
 for(let i=0;i<6;i++){
  const A=Math.abs(x),B=Math.abs(y);
  if(A<a&&B<3*a){
   if(a-A<2||3*a-B<2||new Set([a-A,a+A,3*a-B,3*a+B]).size!==4)throw Error("distinct");
   S.add([A,B].join());
  }
  [x,y]=[(x-3*y)/2,(x+y)/2];if(!Number.isInteger(x)||!Number.isInteger(y))throw Error("unit");
 }
 }return S.size;
}
const out=Array(5).fill(null);let checks=0;
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
const p=P[i][0],q=P[j][0],v=p*q;if(v>limit)break;
const k=hit(P[i],P[j]);if(!out[k]||v<out[k][0]*out[k][1])out[k]=[p,q];
checks++;
}

if(String(out)!=="13,19,7,19,7,13,37,61,61,271"||checks!==520)
 throw Error("minimum profiles");
```

Higher repeated split depth is a different repair mechanism, and no part of this exact shell count proves universal Pollock coverage.
