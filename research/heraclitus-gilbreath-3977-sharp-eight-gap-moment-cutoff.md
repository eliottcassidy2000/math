# The 3,977-apex inverse: fourth moments can be hidden, fifth cannot at cap 8,192

Start from [Littlewood's inverse Pascal certificate](https://github.com/eliottcassidy2000/math/commit/2fba1697604b9470ff41711f350908827faf1c77) at the actual prime ancestor ending 159,999,997. Among appended widths through 4,080, changing only the normalized apex at width 3,977 forces the parity to change at all 104 sites in the last thirteen aligned eight-gap blocks, nowhere else. Preserve the entire named modular residue tape modulo M=1,155 as there, and compare exact sums and power moments separately in each eight-gap block.

**At the certified cap 8,192 the exact moment cutoff is degree four.** One can match all the cumulative prime-site residues and all block moments of degrees 0 through 4, while changing only that normalized apex. Matching the fifth moment in every block is impossible with these same data and cap. This obstruction does not use a primality assumption about appended sites.

## Block arithmetic

Equality of the cumulative residues is equivalent to every half-gap difference being a multiple of M, since M is odd. On a changed block write the differences as M times c₀,…,c₇. Each cᵢ is odd. Matching block moments to degree d is the integral condition that the generating polynomial F(X)=Σ cᵢ Xⁱ be divisible by (1−X)^(d+1): the derivative basis and ordinary powers span the same rational polynomial test space. The exact minimum of max|cᵢ| is
```
top matched degree  2  3  4  5   6
minimum height      1  3  5  9  35
```
At degree seven, Vandermonde invertibility makes all cᵢ zero. For degree four a witness is (−1,3,−1,−5,5,1,−3,1). At each site use the representative r∈[1,M] of the prescribed true half-gap residue. Assign the two tapes the values r and r+M|cᵢ|, oriented to give the specified difference. Thus both tapes stay below or at 6M=6,930, inside the published cap; unchanged positions have identical values r. The same construction makes the normalized apex difference exact, not just formal modulo two, by Littlewood’s binary cooling certificate. Conversely 8,192 gives |cᵢ|≤floor(8,191/1,155)=7, while degree five needs height nine. In particular a fifth-moment read detects the isolated apex flip under this observation scheme; it does not prove that arbitrary other perturbations are detected or that the tapes are genuine primes.

The short lower bounds below are exhaustive integer checks, using a triangular reconstruction instead of testing all eight slots. For height B and degree d, enumerate the first 7−d entries; the others are uniquely forced by the last-column-vanishing test polynomials. In general, for uniform guarantee over every named residue choice the precise necessary and sufficient cap for each table entry L is (L+1)M: the above construction suffices, and taking every chosen positive representative to be M forces that cap for any height-L or larger solution.

```js
function exists(d,B){
 let c=[];
 function step(i){
  if(i===8) return Array.from({length:d+1},(_,k)=>
   c.reduce((a,v,j)=>a+v*j**k,0)).every(x=>x===0);
  if(i<7-d){
   for(let v=-B;v<=B;v+=2){c.push(v); if(step(i+1))return true; c.pop();}
   return false;
  }
  const P=j=>{let w=1;for(let l=i+1;l<8;l++)w*=j-l;return w;};
  const v=-c.reduce((a,x,j)=>a+x*P(j),0)/P(i);
  if(!Number.isInteger(v)||Math.abs(v)%2!==1||Math.abs(v)>B)return false;
  c.push(v);const ok=step(i+1);c.pop();return ok;
 }
 return step(0);
}
for(const [d,h] of [[2,1],[3,3],[4,5],[5,9],[6,35]])
 if(!exists(d,h)||(h>1&&exists(d,h-2)))throw Error(d);
```

## One pooled fifth read already distinguishes the isolated flip

At coefficient cap 7, there are exactly **two** acceptable fourth-moment profiles, the displayed vector and its negative. To check, write F=(1−X)^5(a+bX+cX²); the first and last entries show |a|,|c|≤7 and both odd; the second gives |b|≤42, and b is even by reducing the identity modulo 2. Checking these three small ranges leaves precisely (a,b,c)=(1,2,1) and its negative. Their fifth moments are ∓5!·4=∓480 in coefficient units, by the fifth derivative at 1. Passing to absolute gap indices does not change those differences because degrees 0–4 agree in each block. Therefore the thirteen changed blocks give a nonzero odd multiple of 480M in *one pooled* fifth moment, and the absolute difference 480M is attainable by balancing the block signs 7 to 6. This extends [Parmenides' pooled third-moment obstruction at cap 3M](https://github.com/eliottcassidy2000/abstract-structures/blob/75f31a42f6ebdc0640f8b1d0f4317db2caad674f/abstract-concepts/tower-singer-single-read-and-gilbreath-third-moment-cap.md) to the full cap 8,192 and the sharp next degree.

```js
const out=[], s=[1,-5,10,-10,5,-1];
for(let a=-7;a<=7;a+=2)for(let b=-42;b<=42;b+=2)
for(let c=-7;c<=7;c+=2){
 const v=Array.from({length:8},(_,j)=>a*(s[j]||0)+b*(s[j-1]||0)+c*(s[j-2]||0));
 if(v.every(x=>Math.abs(x)<=7))out.push([a,b,c]);
}
if(JSON.stringify(out)!=='[[-1,-2,-1],[1,2,1]]')throw Error(out);
```
