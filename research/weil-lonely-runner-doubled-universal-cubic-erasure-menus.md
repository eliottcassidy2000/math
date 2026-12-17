# Erasure-stable doubled cubic menus at clock 64

The [common two-cubic menu](https://github.com/eliottcassidy2000/math/blob/fa9b172e43418c1726566d81caba239f29be6b4a/research/lonely-runner-common-two-cubic-menu-characteristic31-short-base.md) covers characteristic 31 and every odd characteristic whose stable base clock is at most 32. The new check is restricted to the eight physically doubled cubics from the [universal 32-clock menu](https://github.com/eliottcassidy2000/math/blob/f2caba244f9f9a33a848d2ef8a15634274c28249/research/fermat-lonely-runner-clock32-universal-fixed-cubic-all-characteristics.md). It yields an exact whole-cubic erasure profile with the singleton kept. It does not cover characteristic 193 or produce a continuous lonely time.

Order the 64-clock offset pairs as
```
(2,14), (2,20), (4,10), (4,12), (4,16), (4,20), (4,24), (4,26).
```
Each alone repairs a failed singleton at every short-base characteristic. At characteristic 31, **all unordered pairs except two** repair at every primitive root. The two bad pairs are
```
(2,14) with (2,20);       (4,10) with (4,26).
```
They are disjoint. Each fails at eight of the sixteen multiplier representatives modulo 32, each with exactly 64 common-zero words modulo overall sign. Thus no three of the eight cubics can vanish together at a singleton failure, but two can.

## Exact deletion budgets

A six-cubic clique of good pairs is obtained by dropping (2,20) and (4,26); any six-clique comes from choosing one endpoint of each bad pair to drop. For 0≤r≤4, choose any r+2 elements of that clique. After losing any r named cubic reports, two good survivors remain at 31 and at least one remains at all short-base characteristics. The size r+2 is optimal even without the eight-menu restriction at clock 64: otherwise the erasure could leave a single fixed cubic, which is [impossible at 31](https://github.com/eliottcassidy2000/math/blob/42da54b3fe437b094653459f2860f1d9b31d4c64/research/gauss-lonely-runner-characteristic31-exact-two-cubic-menu.md). For five erasures the full bank of eight is sufficient and uniquely minimal within this menu: any seven includes a bad pair, which can be left as the only survivors. For six erasures no bank within the eight succeeds. These are flagged losses of entire cubic probes, with a trusted singleton, not parity errors in a sign mask.

The positive statements lift to 64H for dyadic H by scaling all offsets by H using the [strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md). The counterexamples lift in the same class by copying a failing short mask into all lanes. At wider clocks, no claim is made about optimality against all off-stride alternatives.

## Named-root census

Use the root a in F_(31²) satisfying a²=3a+1. Exhaust singletons vanishing at a by matching signed half-word sums; there are 2,231,808 up to sign. Evaluate the eight cubics and record simultaneous failures. The eight translation classes are closed under odd multiplier images, so the same census can check all primitive roots via the action on the ordered pairs. Keeping the two probes in the same multiplier image matters: separate per-root coverage counts would not certify the graph.

Archive bridges: [root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) keeps the primitive-root action named, [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) separates a finite repair from global descent, and [guarded observation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) keeps whole-probe deletion separate from the individual arithmetic reads.

## Reproducible search

```js
function census(){
const p=31,mod=x=>(x%p+p)%p,R=[];let a=1,b=0;
for(let j=0;j<32;j++){R.push([a,b]);[a,b]=[b,mod(a+3*b)];}
if(a!=30||b)throw Error("order");
const A=R.reduce((s,v)=>mod(s+v[0]),0)*16%31,B=R.reduce((s,v)=>mod(s+v[1]),0)*16%31;
const T=Array.from({length:4},(_,i)=>{let L=new Uint16Array(256);for(let z=1;z<256;z++){const h=z&-z,[a,b]=R[8*i+31-Math.clz32(h)];const x=L[z^h];L[z]=mod((x&255)+a)+256*mod((x>>8)+b);}return L;});
const [t0,t1,t2,t3]=T;
let lower=Array.from({length:961},()=>[]);for(let x=0;x<65536;x+=2){const a=t0[x&255]+t1[x>>8];lower[mod(a&255)+31*mod(a>>8)].push(x);}

const universal=[[2,14],[2,20],[4,10],[4,12],[4,16],[4,20],[4,24],[4,26]];
const cm=(i,j)=>{const T=[0,i%32,j%32];return Math.min(...T.map(o=>T.reduce((s,k)=>s+2**((k-o+32)%32),0)));};
const pool=new Map();for(const [i,j] of universal)for(let u=1;u<32;u+=2)pool.set(cm(i*u,j*u),[i*u%32,j*u%32]);
const P=[...pool.values()],f=Array.from({length:P.length},()=>new Uint32Array(P.length)),rot=new Int32Array(32),hits=[];
const U=P.map(t=>t[0]),V=P.map(t=>t[1]);let words=0;
for(let y=0;y<65536;y++){const h=t2[y&255]+t3[y>>8],arr=lower[mod(A-(h&255))+31*mod(B-(h>>8))];
 for(const z of arr){const x=(y<<16)|z;words++;for(let i=1;i<32;i++)rot[i]=(x>>>i)|(~x<<(32-i));hits.length=0;
 for(let j=0;j<P.length;j++){const s=x^rot[U[j]]^rot[V[j]],e=t0[s&255]+t1[(s>>>8)&255]+t2[(s>>>16)&255]+t3[s>>>24];if((e&255)%31===A&&(e>>8)%31===B)hits.push(j);}
 for(let i=0;i<hits.length;i++)for(let j=i+1;j<hits.length;j++)f[hits[i]][hits[j]]++;
 }}
const canon=(i,j)=>{const T=[0,(i%32+32)%32,(j%32+32)%32];return Math.min(...T.map(o=>T.reduce((s,k)=>s+2**((k-o+32)%32),0)));};
return {P,words,f:f.map(r=>Array.from(r)),universal};}
const r=census();
const cm=(i,j)=>{const T=[0,i%32,j%32];return Math.min(...T.map(o=>T.reduce((s,k)=>s+2**((k-o+32)%32),0)));};
const idx=new Map(r.P.map(([i,j],k)=>[cm(i,j),k]));
const bad=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 let w=[];for(let u=1;u<32;u+=2){
  const [x,y]=[r.universal[i],r.universal[j]].map(([h,k])=>idx.get(cm(h*u,k*u))).sort((p,q)=>p-q);
  if(r.f[x][y])w.push([u,r.f[x][y]]);
 }
 if(w.length)bad.push([i,j,w]);
}
const compact=bad.map(([i,j,w])=>[i,j,w.length,w.every(t=>t[1]===64)]);
if(r.P.length!==8||r.words!==2231808||JSON.stringify(compact)!=="[[0,1,8,true],[2,7,8,true]]")throw Error(JSON.stringify({compact,words:r.words}));
console.log(bad);
```
