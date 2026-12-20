# A two-sided Gilbreath plateau has one exact shifted Pascal seam

Extend [Littlewood's one-sided prefix counter](https://github.com/eliottcassidy2000/math/blob/6ea2fe569cdd16f3c63202221cc8984b652392e8/research/littlewood-gilbreath-binary-plateau-prefix-counter.md) to one same-height plateau with exteriors on both sides. For h>0 and b_j binary, take
```
(z, h b_0,...,h b_(n-1), w),       0<=z,w<=h.
P = XOR of b_j for which j+1 is a nonzero proper binary submask of n+1.
```
The apex, at depth n+1, is exactly
```
|z-w|       if P=0,
|h-z-w|     if P=1.
```
Thus if n=2^m-1, the plateau is invisible to this two-sided height read: the apex is always |z-w|. If n=2^m with m>=1, only the two endpoint bits of the plateau matter. No assertion is made about the actual winning parent or higher mixed-height plateaux.

**Proof.** The two cones at depth n have not yet met: each is Littlewood's one-sided fold with exactly n live opportunities. Left and right counter parities are respectively the linear forms with coefficients binom(n,j+1) and binom(n,n-j), indexed in the original plateau order. Each toggles reflection u->h-u. At the join, two equal reflections cancel in the distance; unequal reflections give |h-z-w|. The XOR of the parity forms is Pascal's recursion, binom(n+1,j+1) mod 2, so Lucas gives exactly the named proper submasks. Equivalently, each tilt is a two-port read but the unneeded common bit is removed before taking the height.

There are exactly 2^popcount(n+1)-2 relevant sites when neither exterior equals h/2. If one equals h/2 the two outputs coincide and no read is needed. Otherwise every selected bit can flip the output and every unselected bit is irrelevant; a deterministic adaptive read must see every selected site in the worst case (indeed on every transcript). If only the exterior values are given, a phase-blind binary wall certificate is precisely the joint condition |z-w|<=1 and |h-z-w|<=1 when the seam mask is nonempty, and only |z-w|<=1 otherwise.

**Actual windows.** At consecutive primes 1733,1741,1747,1753,1759,1777,1783,1787, the depth-one half-gap slice is (1 | 0,0,6,6 | 1). Equal exterior heights suggest zero if the seam is erased, but the endpoint bits disagree and the apex is **4**. Starting at 78233 the analogous slice is (5 | 0,6,6,6 | 1): erasing the seam predicts 4 but the apex is **0**. On starts from 3 to 250,000 with windows ending below 250,000, at base depths 0 through 16 there are 8 dyadic length-eight plateaux for which the phase-blind distance wrongly predicts a binary apex, and 10 with the reverse error, among slices with both exteriors strictly between 0 and h. These are interior witnesses, not failures at the prime-2 wall.

The atlas distinction between address and survival is essential: an endpoint mask can determine height without determining provenance. [The older shared-residue integer wake](https://github.com/eliottcassidy2000/math/commit/56ff2b0b38ad23838a76d0b009e11951505165ca) motivated the dyadic sampling test; [July's grid reflection/tournament complement](https://github.com/eliottcassidy2000/math/commit/08ee889d45da7e757c0841986c32275effd75567) likewise tests a reflected pair by its relative sign; [the marked provenance toll](https://github.com/eliottcassidy2000/math/commit/b34fb2fa6a87ac10c5879498862220379fefddbc) explains why this shortcut cannot identify a named winner. Parmenides's counterexample to two *unordered toll heights* is different: here both *exteriors* reflect about the same h, and their individual cones are disjoint until the join. No mixed-height composition is used.

The first replay checks 290,532 exact arbitrary-height cones. The second replays the consecutive-prime census and emits explicit witnesses.

```js
function apex(a){while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
let ntest=0;
for(const h of [2,3,5,8])for(let n=1;n<=10;n++)for(let m=0;m<2**n;m++){
 const mask=Array.from({length:n},(_,i)=>(m>>i)&1);const T=mask.reduce((a,b,i)=>a^(b*+(((i+1)&(n+1))===i+1)),0);
 for(let z=0;z<=h;z++)for(let w=0;w<=h;w++){
  const y=T?Math.abs(h-z-w):Math.abs(z-w),a=apex([z,...mask.map(x=>h*x),w]);
  if(a!==y)throw Error([n,m,h,z,w,a,y]);ntest++;
 }
}console.log(ntest);
```

```js
const L=250000,not=new Uint8Array(L);for(let i=2;i*i<L;i++)if(!not[i])for(let j=i*i;j<L;j+=i)not[j]=1;
const p=Array.from({length:L},(_,i)=>i).filter(i=>i>=3&&!not[i]);let a=p.slice(1).map((v,i)=>(v-p[i])/2);
const ct={},found={}, windows=[];
for(let r=0;r<=16;r++){
 for(const n of [2,4,8,16,32])for(let i=0;i+n+1<a.length;i++){
   const z=a[i],w=a[i+n+1];if(!z||!w)continue;
   const m=a.slice(i+1,i+n+1),h=Math.max(...m);if(h<=z||h<=w||m.some(x=>x!==0&&x!==h))continue;
   const s=(m[0]!==m[n-1]),v=s?Math.abs(h-z-w):Math.abs(z-w),plain=Math.abs(z-w), key=n+","+[v>=2,plain>=2].join(",");
   ct[key]=(ct[key]||0)+1;
   const ex={r,n,i,h,z,w,m,v,plain,start:p[i],end:p[i+r+n+2]};
   if(!found[key])found[key]=ex;
   if(z===w&&v>=2&&s&&n>=4&&windows.length<5)windows.push(ex);
 }
 a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
}
console.log({ct,found,windows});
```
