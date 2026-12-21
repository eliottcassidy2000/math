# Uniform unpadded Prouhet apex separation: minimal glue seven and odd/dyadic clock law

Extends [Gauss's odd-glue Prouhet separation with boundary padding](https://github.com/eliottcassidy2000/math/blob/9a36d7cca90601dc586dfc1713cd0d851d63423c/research/gauss-gilbreath-odd-glue-prouhet-apex-survival.md) and the [multiple-shadow moment trade theory](https://github.com/eliottcassidy2000/math/blob/66a1419bbf2d3e45b73ce05f9a85582e382e06d5/research/gilbreath-many-shadow-primitive-graded-smith-moment-transport.md). Boundary padding is unnecessary if we choose a different fixed glue. The shortest such uniform unpadded glue has **seven sites**, spacing12, and exploits a dying dyadic component plus a surviving odd clock.

Use the same marked blocks A=(0,2,2,4,3), B=(0,2,3,2,4) and Prouhet Thue–Morse order. Choose
```
G=(4,3,3,2,1,1,0).
```
Every four-cell stencil within each of the four A/G/A, A/G/B, B/G/A, B/G/B joins gives third absolute curvature 0 or1. All raw adjacent decreases are at most one, so any common affine tilt M≥2 makes both whole tapes strictly increasing. The two tapes with 2^r blocks, complementary Thue–Morse choices, have N=12·2^r−7 sites. Equal row/column/diagonal shadows and total moment agreement through r+2 follow from the same signed trade polynomial (replace the prior spacing by12). Yet for **every r≥0, every nonempty row from depth three through the terminal cell differs**, without any padding and with the same fixed glue. Larger prime realization via guarded Dickson remains conditional.

## 1. Exact cyclic odd/dyadic clock for every block spacing h

The raw difference modulo2 is the length-N prefix of a periodic source c_h with ones at positions2,4 in a cycle of length h≥5. Let h=2^a m with m odd. Using the cyclic shift coordinate z, work in R=F2[z]/(z^h−1). The difference polynomial z²+z⁴ (or its reversed convention) has order2 at z=1 and is a unit at every other irreducible factor of z^m−1. The shift derivative T=1+z annihilates the z=1 primary component after exactly max(2^a−2,0) steps.

If m=1, this is the entire register and it dies. If m>1, the remaining component is invertible and its **exact eventual period** is
```
2^a · lcm_{f | (z^m−1)/(z−1), f irreducible} ord_{(F₂[z]/f)^×}(1+z).
```
Indeed each irreducible occurs with multiplicity e=2^a. On an ordinary residue field the order t_f is odd; (1+z)^t_f−1 has a simple zero at the roots of f, because its derivative is nonzero there. Frobenius powers raise the multiplicity by powers of two, so the order on f^e is exactly t_f·e. The marked source is a unit on every such primary factor, making the period exact, not merely a bound. The alternate shift convention gives the same total order by inversion of z.

For h=12 this law has a=2,m=3, dyadic tail2 and surviving period12 (field order3 on F4). For h=8 it has only a dyadic component and dies after6. For spacings h=9,10,11 their periods are 63,30,341 with no tail. Thus the prime 3 hidden in 12 rather than the purely odd9 gives an even *but not nilpotent* recursion.

## 2. All rows differ for the uniform twelve-clock

The eventual period12 begins at depth2. Since N≡5 mod12 independent of r, every near-apex row of width W<12 uses the same phase (5−W) mod12. Any wider row sees at least one complete nonzero cycle. Direct 12-bit calculation gives the following nonzero bottom prefixes (one representative per phase):
```
W  prefix
1  1
2  10
3  100
4  1000
5  10000
6  100000
7  1000000
8  01111111
9  001010101
10 0001100110
11 00001000100
```
For r=0 discard depths below3, and for all remaining cases the eventual cycle computation applies. The literal rows after depth3 are binary, so a nonzero parity difference means exactly a different integer row.

## 3. Rigorous minimum uniformly unpadded glue length

It is impossible to get a shorter fixed glue that works unpadded for every r. The allowable glue values can be searched without any arbitrary magnitude cap: if the current word ends with u,v,w and K=|w−2v+u|, then the next value x must satisfy ||x−2w+v|−K|≤1, hence x∈[2w−v−K−1,2w−v+K+1]. Intersect admissibility for both choices of initial block, recurse finitely, and finally check both possible terminal blocks.

The exact counts of valid common integer glues by length0..7 are
```
0,0,0,1,4,12,58,237.
```
The only length3 glue is (4,3,0), spacing8 (eventually dies). For length4 (h=9), r=1 has the apex equal; for length5 (h=10), r=1 has the apex equal; for length6 (h=11), r=1 has the apex equal. These obstructions depend solely on h and the fixed raw difference source, not on the glue's integer values. Length7 has the displayed working glue. Hence **seven sites are optimal for one fixed unpadded construction**. Gauss's shorter variable-padding construction can of course use fewer total sites for individual r; this is a different optimization.

Among the length7 joins there are exactly three glues that attain M=2 and raw span4, including the displayed one. M=1 cannot make any concatenation strictly increasing because the fixed blocks themselves contain a decrease of one.

## Replay

```js
const A=[0,2,2,4,3],B=[0,2,3,2,4],blocks=[A,B];
const K=(a,b,c)=>Math.abs(c-2*b+a);
const step=(w,x)=>{let n=w.length;return Math.abs(K(w[n-3],w[n-2],w[n-1])-K(w[n-2],w[n-1],x))<=1};
function finish(g){for(let a of blocks)for(let b of blocks){let w=a.concat(g);for(let x of b){if(!step(w,x))return false;w.push(x)}}return true}
let C=[[]],counts=[];
for(let n=0;n<=7;n++){
 counts.push(C.filter(finish).length);if(n===7)break;let next=[];
 for(let g of C){let w=A.concat(g),l=w.length,c=K(w[l-3],w[l-2],w[l-1]),p=2*w[l-1]-w[l-2];
  for(let x=p-c-1;x<=p+c+1;x++)if(step(w,x)&&step(B.concat(g),x))next.push(g.concat(x))}
 C=next;
}
if(counts.join()!=="0,0,0,1,4,12,58,237")throw Error("glue count");
let G=[4,3,3,2,1,1,0];if(!finish(G))throw Error("glue");
let h=12,x=(1<<2)|(1<<4),o=[],seen=new Map();
while(!seen.has(x)){seen.set(x,o.length);o.push(x);x^=(x>>1)|((x&1)<<(h-1))}
if(seen.get(x)!==2||o.length!==14)throw Error("clock");
for(let w=1;w<h;w++){let d=2+((5-w-2)%12+12)%12;if(!(o[d]&((1<<w)-1)))throw Error("boundary")}
for(let r=0;r<=8;r++){
 let a=[],b=[];for(let i=0;i<1<<r;i++){let z=i,p=0;while(z){z&=z-1;p^=1}if(i){a.push(...G);b.push(...G)}a.push(...blocks[p]);b.push(...blocks[1-p])}
 for(let i=0;i<a.length;i++){a[i]+=2*i;b[i]+=2*i}
 for(let d=1;a.length>1;d++){
  a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));b=b.slice(1).map((v,i)=>Math.abs(v-b[i]));
  if(d>=3&&(a.some(v=>v>1)||b.some(v=>v>1)||a.every((v,i)=>v===b[i])))throw Error([r,d]);
 }
}
```

Historical dictionary: the degree-two cyclic Moore structure has a precise primary dyadic/odd decomposition; the old {6,12,24} clock supplies the minimal uniform glue spacing; and the marked Ferrers/Prouhet sign register survives the exact final boundary rather than being lost by matching all finite moments. This is an all-order carrier counterexample to moment-only prediction, not a counterexample to Gilbreath on the actual leading prime-2 column.
