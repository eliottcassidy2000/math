# The exact two-port test is a cube-square plus its affine planes

[Parmenides's cube](https://github.com/eliottcassidy2000/abstract-structures/blob/b961131c923bab86fe290b5e43bf0e00b144e604/abstract-concepts/elliptic-four-erasure-qr-two-port-cube-clebsch.md) retains the twelve outside-weight-three pairs. The 26 next comparisons also have a uniform geometry: **twelve distance-two edges and all fourteen affine planes of the binary cube**. This recovers and explains the 144 normalized charts in [Shannon's exact 24-lane result](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md).

Write f for the five free inside bits modulo simultaneous complement, taking values in the four-dimensional quotient. Root f(0)=0. On a cube edge the difference must be in the ten Clebsch-complement differences. Distance-two endpoints must have different colors. The four colors of every affine plane must XOR to a nonzero value. In other words, in every nonzero direction the four unordered parallel pair differences are all distinct: two such pairs make one affine plane, and equality of their differences is precisely zero plane sum. This is the *entire* two-port distance test, since outside weights at least five need no inside contribution. It is a local equivalence, not a second proof of the global optimum.

Direct enumeration gives 17,280 rooted color maps, all spanning rank four. Their kernels give exactly 144 different charts; each accounts for 120 color maps, precisely one free orbit of permutations of the five free sites. A map is encoded by its seven non-root vertex colors, and a spanning map cannot be fixed by a nontrivial permutation of the five sites. In **96** kernel charts all eight cube colors are distinct; in the other **48** exactly one antipodal pair collides. No valid chart has XOR zero on the whole cube. The collision restriction is also visible without counting: only antipodes can collide, and two antipodal coincidences violate the affine-plane check in direction 111.

### Reproducible verification

For each nonzero linear form h on F2^3, its two fibers are the fourteen affine planes. Encode a subset by the seven bits at cube vertices 1 through 7, omitting the rooted vertex 0. The resulting mask is the linear read on the vertex colors. The code first verifies the 12 and 26 masks against the QR residual for each of the three pivot orbits, then counts kernels. 

```js
let E=[],P=[],A=[];
function wt(x){let n=0;for(;x;x&=x-1)n++;return n;}
function mark(v){return v?1<<(v-1):0;}
for(let x=0;x<8;x++)for(let y=x+1;y<8;y++){
  if(wt(x^y)===1)E.push(mark(x)^mark(y));
  if(wt(x^y)===2)P.push(mark(x)^mark(y));
  if(wt(x^y)===3)A.push(mark(x)^mark(y));
}
for(let h=1;h<8;h++)for(let b of [0,1]){
 let s=0;for(let x=0;x<8;x++)if((wt(x&h)&1)===b)s^=mark(x);
 P.push(s);
}
const D=[0];for(let g of [313,626,1252,2504,5008,10016,20032,40064])D.push(...D.map(x=>x^g));
const eq=(a,b)=>String(a.slice().sort((x,y)=>x-y))===String(b.slice().sort((x,y)=>x-y));
for(let [t,L] of [[1,[0,208,8,96,2,76,24,64]],[2,[0,77,9,13,1,157,25,45]],[8,[0,177,3,149,1,209,17,145]]]){
 const C=[[],[],[],[],[]],seen=new Set();
 for(let s=0;s<128;s++){
  let u=0;for(let j=1;j<8;j++)if(s&mark(j))u^=L[j];
  seen.add(Math.min(u,u^t));
  const d=wt(D[u]&~D[t]);if(d<=4)C[d].push(s);
 }
 if(seen.size!==128||!eq(C[0],[0])||C[1].length||C[2].length||!eq(C[3],E)||!eq(C[4],P))throw Error("QR cube");
}
function count(E,P){
const pc=[0];for(let i=1;i<128;i++)pc[i]=1+pc[i&(i-1)];
const V=[0],X=Array(128).fill(0),out={},el=Array.from({length:8},()=>[]),pl=Array.from({length:8},()=>[]);
for(const [ls,T] of [[E,el],[P,pl]])for(let s of ls)T[32-Math.clz32(s)].push(s);
function dfs(d){
 if(d===8){let k=X.map((x,i)=>x===0?i:-1).filter(i=>i>=0).join(',');out[k]=(out[k]??0)+1;return;}
 const h=1<<(d-1);
 for(let c=0;c<16;c++){
   if(el[d].some(s=>![2,3].includes(pc[X[s^h]^c]))||pl[d].some(s=>X[s^h]===c))continue;
   for(let i=0;i<h;i++)X[i^h]=X[i]^c;
   dfs(d+1);
 }
}
dfs(1);return out;
}
const K=count(E,P), h=[0,0];
if(Object.keys(K).length!==144)throw Error("kernel count");
for(let [k,n] of Object.entries(K)){
 const z=k.split(",").map(Number), c=A.filter(a=>z.includes(a)).length;
 if(n!==120||z.length!==8||z.includes(127)||c>1)throw Error("kernel profile");
 h[c]++;
}
if(String(h)!=="96,48")throw Error("collision census");
console.log(h);
```
