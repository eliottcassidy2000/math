# Thirteen-wheel complement mixing: exact small shores after arbitrary relabeling

For [Brouwer's published bank A of 166 six-sets](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H), permit an arbitrary coordinate permutation before complementing the other copy. The maximum size of a mix when a named shore contributes exactly 1, 2, or 3 rows is respectively **160, 155, 150**. All three are sharp, even if the named shore must be the smaller one. Exchanging the shores is equivalent to complementing every row and undoing the permutation. In particular relabeling buys no improvement for one row, but does for two and three: in the original alignment the corresponding maxima are 160, 153, 147.

The earlier [fixed-alignment vertex-cut certificate](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) applies to larger shores in that single alignment. This calculation does not exclude improvements with both shores of size at least four when relabeling is allowed. The global 166–198 bracket does not change.

## Proof and witnesses

Fix the left bank and take the chosen right *pre-complement* supports as an ordered tuple T. A left row is excluded exactly when it meets at least one support of T in at most one coordinate. Thus a chosen k-tuple yields exactly 166+k−N(T) rows by retaining all nonconflicting left rows. Whether T can come from a coordinate image of the original bank is determined by the named Venn-region counts: map like coordinates one by one. For two sets, intersection size suffices; for three equal-size sets, the three pair intersections and the triple intersection reconstruct all eight counts by inclusion–exclusion.

Enumerate six-sets using thirteen-bit masks; each candidate's conflict set is stored as six machine words. For k=1,2,3 the least possible union of these conflict sets is 7,13,19. The three-set enumeration skips a pair whenever its union already exceeds the incumbent and checks the named Venn signature before updating it. The following rows witness the minima (hexadecimal): for k=1 use 093C; for k=2 map (003F,00CF) to (04E5,05C3); for k=3 map (003F,00CF,0157) to (0457,04E5,0535). Saving all compatible rows on the opposite shore attains the counts.

## Replay

Run the following in Node with the public bank file as its first argument.

```js
const lines=require("node:fs").readFileSync(process.argv[2],"utf8").split(/\r?\n/);
const A=lines.map(x=>x.trim()).filter(x=>/^[0-9a-f]+$/i.test(x)).join("").match(/.{4}/g).map(x=>parseInt(x,16));
const r=(function(A){
const pc=new Uint8Array(8192);for(let i=1;i<8192;i++)pc[i]=pc[i>>1]+(i&1);
const hit=(a,b)=>pc[a&b]<=1, good=(a,b)=>pc[a&b]<=4, B=Array.from({length:8192},(_,i)=>i).filter(i=>pc[i]===6);
const dsize=(I,J)=>{let n=0;for(let k=0;k<6;k++){let x=(I[k]|J[k])>>>0; x-=((x>>>1)&0x55555555); x=(x&0x33333333)+((x>>>2)&0x33333333);n+=(((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}return n};
const bits=B.map(x=>{const r=new Uint32Array(6);A.forEach((y,i)=>{if(hit(x,y))r[i>>5]|=1<<(i&31)});return r;});
const sw=new Set();for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)sw.add(pc[A[i]&A[j]]);
const m1=Math.min(...bits.map(z=>dsize(z,z)));
let m2=1000,p2=[],C={};for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(good(B[i],B[j])&&sw.has(pc[B[i]&B[j]])){const n=dsize(bits[i],bits[j]);C[n]=(C[n]??0)+1;if(n<m2){m2=n;p2=[B[i],B[j]];}}
let m3=25,p3=[],pt=0,at=0;
const S=new Map();for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(j!==i)for(let k=0;k<A.length;k++)if(k!==i&&k!==j){
 const x=A[i],y=A[j],z=A[k],ab=pc[x&y],ac=pc[x&z],bc=pc[y&z],u=pc[x&y&z],s=ab+8*ac+64*bc+512*u;if(!S.has(s))S.set(s,[x,y,z]);}
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(good(B[i],B[j])&&dsize(bits[i],bits[j])<=m3){
 const U=bits[i].map((x,k)=>x|bits[j][k]),ab=pc[B[i]&B[j]], w=B[i]&B[j];pt++;
 for(let k=j+1;k<B.length;k++)if(good(B[i],B[k])&&good(B[j],B[k])){
  const n=dsize(U,bits[k]);if(n>m3)continue;
  const s=ab+8*pc[B[i]&B[k]]+64*pc[B[j]&B[k]]+512*pc[w&B[k]];if(!S.has(s))continue;
  at++;if(n<m3||!p3.length){m3=n;p3=[[B[i],B[j],B[k]],S.get(s)];}
 }
}
return {m1,m2,p2,m3,p3,sw:[...sw],C,pt,at};
})(A);
if(A.length!==166||r.m1!==7||r.m2!==13||r.m3!==19)throw Error(JSON.stringify(r));
const pop=x=>x.toString(2).replace(/0/g,'').length;
const hit=(x,y)=>pop(x&y)<=1,N=T=>A.filter(a=>T.some(x=>hit(x,a))).length;
function permutation(from,to){
 const bucket=(R,j)=>R.reduce((n,x,k)=>n+((x>>j&1)<<k),0);
 const U=Array.from({length:1<<from.length},()=>[]);
 for(let j=0;j<13;j++)U[bucket(to,j)].push(j);
 const pi=Array.from({length:13},(_,j)=>U[bucket(from,j)].shift());
 if(pi.some(x=>x===undefined))throw Error("no mapping");
 return pi;
}
for(const [from,to,m] of [[[63],[2364],7],[[63,207],r.p2,13],[...r.p3,19].map((_,i,t)=>i===0?t[1]:i===1?t[0]:t[2])]){
 const pi=permutation(from,to);
 const f=x=>pi.reduce((y,k,j)=>y+((x>>j&1)<<k),0);
 if(from.some((x,i)=>!A.includes(x)||f(x)!==to[i])||N(to)!==m)throw Error("witness");
 console.log({from,to,pi,conflicts:m});
}

```
