# Restoring the full large rail costs at most one slot at the mixed ceiling

At **68,400 wrong replies**, let (s_0) be the minimum small-bank size with every nonconstant large slot kept and the mandatory slots retained. Then the global minimum total number of distinct slots is **either (274176+s_0) or (274175+s_0)**. A strict improvement over the full-large optimum can occur only through the **64 exceptional two-omission pairs**, not the other 704 such pairs or any one-omission bank. This is for the quotient, not full-phase recovery or primality.

The [maximum-puncture census](https://github.com/eliottcassidy2000/math/commit/3a4b15dba6d861126293dfbbb02e7ca89930532c) says that, after omitting the free constant slot, at most two additional large slots may be omitted. The exact small-bank demands, by CRT rectangles, are:
```
nonconstant large omissions        0    1    2 normal    2 exceptional
four adjacent demands             43   44       45        44,45,44,45 (up to rotation)
two opposite demands              79   80       81             81
number of eligible pairs                         704            64
```
The one-omission row uses [Ramanujan’s independent restoration argument](https://github.com/eliottcassidy2000/math/commit/6441b2f47e8077e9cccbe2300914a756205201a1) that every nonzero slot spends at least one lag-9 reserve in each adjacent rectangle and one lag-14 reserve in each opposite rectangle. It is not needed to bound the exceptional branch.

When restoring one large slot, remove any one nonmandatory small slot. When restoring both after a normal puncture, remove any two. The demands decrease by exactly the number removed on every rectangle, so the total does not rise. For an exceptional puncture all demands fall by at least one, so restore both and remove any one nonmandatory small slot. This costs exactly one. There are always enough nonmandatory slots, since even one opposite rectangle needs at least 79 distinct separations.

## A named-pair obstruction to that possible one-slot gain

In an exceptional bank, call an adjacent phase pair tight if its demand is 44 and its actual distance is 44. After restoring both large slots, removing two nonmandatory small slots fails exactly when both slots separate at least one common tight pair. Other rectangles have slack at least two relative to the full-large demands, and so do the distance-45 and higher pairs in the two exceptional rectangles.

Let (n) be the number of nonmandatory small slots and (m) the number of tight adjacent phase pairs. The mandatory bank alone has minimum adjacent-rectangle distance **2** in each of the four rectangles (exact replay). Hence a tight pair separates at most 42 optional slots. If any optional-slot pair is not jointly covered, two deletions work and the exceptional pattern cannot strictly improve the optimum. Otherwise every optional slot belongs to at least (lceil(n-1)/41ceil) tight pairs: each tight pair containing it covers at most 41 partners. Counting incidences gives
```
m >= ceil(n * ceil((n-1)/41) / 42).
```
For example, a potentially improving 205-small-slot exceptional bank would need at least **22** named tight pairs. The bound is a necessary certificate, not a proof that a strict gain exists. It explains why the two named low-demand rectangles, rather than the numerous opposite-distance constraints, govern this final comparison of omission policies.

## Replay of the mandatory adjacent distances and individual omissions

The no-puncture comparison is an analytic consequence of the pinned census, not a new scan of the 768 deletions. The individual-cut scan independently verifies the one-omission row. Wrap the following block in a JavaScript function.
```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];


const p=2521,S=new Uint8Array(p);for(let y=0;y<p;y++)S[y*y%p]=1;
const U=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,S));
const w=U.map(x=>A.reduce((z,k,j)=>z|((x[k>>5]>>>(k&31)&1)<<j),0));
const m=[22,22,22,22],where=[];
for(let i=0;i<1260;i++)for(let j=(i+1)%4;j<1260;j+=4){const d=pop(w[i]^w[j]);if(d<m[i%4]){m[i%4]=d;where[i%4]=[i,j];}}

const q=274177,Q=new Uint8Array(q);for(let y=0;y<q;y++)Q[y*y%q]=1;
const rows=Array.from({length:64},(_,i)=>bits(q,128,i+8,Q));
const read=(i,k)=>rows[i][k>>5]>>>(k&31)&1;
const min9=[64,64,64,64],min14=[64,64,64,64];
for(let k=1;k<q;k++){
 const a=[0,0,0,0],b=[0,0,0,0];
 for(let r=0;r<64;r++){a[r%4]+=read(r,k)^read((r+9)%64,k);b[r%4]+=read(r,k)^read((r+14)%64,k);}
 for(let r=0;r<4;r++){min9[r]=Math.min(min9[r],a[r]);min14[r]=Math.min(min14[r],b[r]);}
}
if(m.join()!=="2,2,2,2"||min9.some(x=>!x)||min14.some(x=>!x))throw Error("mandatory or raw cuts");
return {m,where,min9,min14};
```
