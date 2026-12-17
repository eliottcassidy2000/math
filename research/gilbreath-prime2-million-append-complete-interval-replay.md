# One million true-prime appends: complete intervals from depth 146

This replay strengthens the [first 50,001 append calculation](https://github.com/eliottcassidy2000/math/blob/e9d3f989bc4db3e87287edbc7313dbcd6f4a6da3/research/gilbreath-prime2-reverse-fold-gap-interval.md) in method, not the known cutoff for ordinary Gilbreath. It checks the complete entrance interval for the first million appends of *actual consecutive primes*, ending at **15,485,917**. The first entirely binary half-gap row on this finite triangle is depth **146**. A hot cell at depth 145 ends at prime **11,116,219**.

For the first 512 appends run the exact reverse test. After that, measure odd mass on the old right edge at depths 146,…,511. Exact integer folds through depth 146 verify the entire row at depth 146 remains binary, so everything deeper is binary and passes the reverse test automatically. The measured mass plus 1 therefore lower-bounds the reverse radius upon reaching the shallow, potentially nonbinary centers. All those centers are bounded by the old maximum initial half-gap; make the same budget cover the incoming half-gap too. The least excess of this budget above both caps is **64**, at the append ending at prime **5,211,803**: budget 141, old cap 77, new half-gap 11. Thus the nonlinear right edge need not be evaluated past depth 146 for this whole segment.

The parity window uses 16 words with the newest bit first. At depth j the edge parity is the XOR of old gap bits at the submasks of j. Updating a 512-bit window and applying the binary subset transform gives all 512 parities, even though the exact nonlinear scan stops much sooner.

```js
function audit(N,L){
  const z=new Uint8Array((L>>>4)+1), hit=x=>z[x>>>4]&(1<<((x>>>1)&7));
  for(let p=3;p*p<=L;p+=2)if(!hit(p))for(let i=p*p;i<=L;i+=2*p)z[i>>>4]|=1<<((i>>>1)&7);
  const a=new Int32Array(512), ring=new Uint32Array(16), w=new Uint32Array(16), masks=[0xaaaaaaaa,0xcccccccc,0xf0f0f0f0,0xff00ff00,0xffff0000];const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x1010101)>>>24;};
  let n=0,p=3,max=0,lo=Infinity,lim=[],hot=0, witness=0, ht=new Uint32Array(512);
  for(let q=5;q<=L&&n<N;q+=2)if(!hit(q)){
    let x=(q-p)/2, y=x;
    if(n<512){let R=1;for(let j=n-1;j>=0;j--){if(a[j]>R)throw [q,j];R+=a[j];}if(x>R)throw q;}
    else{
      w.set(ring);for(let j=0;j<16;j++){let u=w[j];for(let k=0;k<5;k++)u^=(u<<(1<<k))&masks[k];w[j]=u;}
      for(let k=1;k<16;k*=2)for(let j=0;j<16;j++)if(j&k)w[j]^=w[j^k];
      let R=1+pc(w[4]&0xfffc0000);for(let j=5;j<16;j++)R+=pc(w[j]);
      const margin=R-Math.max(x,max);if(margin<lo){lo=margin;lim=[n,q,R,max,x];}
      if(margin<0)throw lim;
    }
    for(let j=0;j<Math.min(n,n<512?512:146);j++){let t=Math.abs(y-a[j]);a[j]=y;y=t;if(a[j]>1)ht[j]=q;}
    if(n>=146){
      if(n<512){if(n===146?a[146]>1:false)throw [q,146]; if(n>146&&a[146]>1)throw [q,a[146]];}
      else if(y>1)throw [q,y];
    }
    if(n<512){a[n]=y;if(y>1)ht[n]=q;if(n===146&&y>1)throw [q,146];}
    for(let j=15;j>=0;j--)ring[j]=(ring[j]<<1)|(j?ring[j-1]>>>31:x&1);
    max=Math.max(max,x);p=q;n++;
  }
  if(n!==N)throw [n,N];return {p,n,lo,lim,hot145:ht[145],max};
}
const r=audit(1000000,15500000);
if(r.p!==15485917||r.lo!==64||r.lim.join()!=="362178,5211803,141,77,11"||
   r.hot145!==11116219||r.max!==77)throw Error(JSON.stringify(r));
```

This checks the height and parity pieces of a certificate at the same right edge. For a later finite cutoff from combining different published numerical inputs, see the [Sponaugle overlap deduction](https://github.com/eliottcassidy2000/math/blob/173833f7fcd2100e64e56f601799e314d457da26/research/gilbreath-complete-entrance-interval-through-sponaugle-anchor.md). No claim is made that row 146 remains binary globally.
