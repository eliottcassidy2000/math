# Native aspect and exact stretch spectrum of the loaded Mondrian clause

For the accepted [2,985-tile stepped exact-one gadget](https://github.com/eliottcassidy2000/math/blob/188d3591d3e6b78f4b901ce8bf80dcbedf1e9472/research/mondrian-equal-area-loaded-exact-one-stepped-gadget.md), the factor 63,505 suffices but is not needed. The native dimensions already have pairwise noncongruent tiles, and the unique horizontal scale making its bounding rectangle square is also collision-free.

## Exact finite calculation

The gadget has common tile area 1 before this horizontal stretch. With height bank H, two distinct oriented tiles collide after stretching widths by a positive factor r precisely when h_i h_j=r. Use the upstream prime P=2^61−1, at which all heights are defined and distinct. Any integer collision multiplier lies between 1 and 252²=63,504, since all heights are at most 252. Enumerate the products of modular heights, keeping only this interval. Exactly 304 unordered pairs pass; all 304 pass the exact rational recheck. They supply **237 distinct forbidden positive integer multipliers**, the least being 6 and the greatest 8712. In particular r=1 works. For r=1156/313 there is no matching modular product at all, so it works without rational rechecks. The distinct-residue check is a certificate of no missing matches, not a heuristic for recovering rational products.

## What tight square closure requires

The source positioning starts the lower cluster at horizontal coordinate 1/4 after the side arm. Its remaining width is `2·333/37+333/17+396/11+75/17 = 78`. The upper cluster ends at the same coordinate by width balance; the tall compensation edge reaches height 289. The native bounding rectangle therefore has width 313/4 and height 289, with lower and left extremes zero. Stretching horizontally by 1156/313 makes the *bounding rectangle* a 289-square and keeps shapes distinct, but leaves the same stepped holes.

The number of common tile areas in that bounding rectangle is invariant under the stretch, namely `(313/4)·289=90457/4`. Thus filling the tight square with additional tiles of the existing common area is impossible, regardless of the hole subdivision. A uniform refinement into L equal-area tiles per original tile requires 4|L even before local shape and area checks. This obstruction is for the tight bounding square, not a square with an added outer margin. The rational-root rejection of false inputs is unchanged by the horizontal stretch.

## Replay extension

Insert this just before the closing brace of the height certificate in the cited source. It uses the same modules, selected orientations, seed, and prime.

```js
const choice=trial(1).ts;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function rat(a,b){const d=gcd(a,b);return [a/d,b/d];}
function exactH(n){
 if(n===1)return [[1n,1n]];
 let H=seeds.map(([a,b])=>rat(BigInt(a),BigInt(b)));
 for(let m=45n;m<=BigInt(n);m+=3n)
   H=[rat(1n,m),rat(m-1n,m*(m-2n)),rat(m-1n,m),
      ...H.map(([a,b])=>rat((m-1n)*b,m*(m-2n)*a))];
 return H;
}
const bank=[], R0=new Set(),cacheH=new Map();
for(let i=0;i<mods.length;i++){
 const [w,d]=mods[i], flip=(choice>>i)&1;
 if(!cacheH.has(w))cacheH.set(w,exactH(w));
 for(let [a,b] of cacheH.get(w)){if(flip)[a,b]=[b,a*BigInt(w)];bank.push([a*BigInt(d),b]);}
 for(const h of heights(w)[flip])R0.add(mul(h,BigInt(d)));
}
const r0=bank.map(([a,b])=>{if(!b||b%P===0n)throw Error('undefined');return mul(a%P,inv(b%P));});
if(r0.length!==2985||new Set(r0).size!==2985||r0.some(a=>!R0.has(a)))throw Error('height mismatch');
const forbidden=new Set(), sq=mul(1156n,inv(313));
let total=0,screen=0;
for(let i=0;i<r0.length;i++)for(let j=0;j<i;j++){
 const R=mul(r0[i],r0[j]);
 if(R===sq)throw Error('tight-square collision');
 if(R<1n||R>63504n)continue;
 screen++;
 const [a,b]=bank[i],[c,d]=bank[j];
 if(a*c===R*b*d){total++;forbidden.add(Number(R));}
}
if(screen!==304||total!==304||forbidden.size!==237||
   Math.min(...forbidden)!==6||Math.max(...forbidden)!==8712)
 throw Error('integer stretch spectrum');
```
