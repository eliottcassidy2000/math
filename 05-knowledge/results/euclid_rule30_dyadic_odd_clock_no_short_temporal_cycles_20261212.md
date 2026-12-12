# No permanently odd Rule 30 clock of temporal period ≤12 at any dyadic seam width ≥8

The tetrahedral clock survival fraction concerns transient odd-weight histories. To look for periodic exceptions at arbitrarily large seam widths, swap the order of the space and time bounds. The following finite census proves: **a Rule 30 orbit of temporal period at most 12 cannot have odd weight at any dyadic ring width m≥8** (hence cannot stay admissible there). At width two the alternating words are fixed. Width four has one labeled eight-cycle of odd states. This does not rule out longer temporal cycles at dyadic widths m≥8.

## Turn time-periodicity into a deterministic spatial recurrence

Let f_p be the p-step output bit on the 2p+1 input sites around site i. By left permutativity, write f_p(x_(i−p),z)=x_(i−p) XOR f_p(0,z), where z is the 2p-bit word on sites i−p+1 through i+p. To require the time-p output at i to equal the time-zero bit x_i, solve uniquely:
\[
 x_{i-p}=x_i\oplus f_p(0,z).
\]
Then shift the 2p-bit word one position to the left. This is a single deterministic map on 4^p states, independent of the spatial ring width.

Its recurrent cycles are exactly the periodic spatial tapes fixed by p time steps, up to spatial rotation, and their lengths are their least spatial periods. In one direction, a tape fixed by time p satisfies the displayed update at every index. In the other, the recurrent state windows overlap consistently, producing a spatially periodic tape; the recurrence guarantees the p-time fixed-point equation at every site. This lets one reject impossible temporal periods for **all** dyadic widths using just one finite graph per p.

An odd-weight word on a power-of-two ring necessarily has full least spatial period: any proper period would repeat an even number of times, yielding even weight. Thus only recurrent spatial cycles of dyadic lengths ≥8 could support the desired clock.

## Exact census

For p=1,...,12 the total numbers of recurrent spatial cycles are 2,2,3,6,5,4,9,9,7,11,4,18. Across all these maps, no dyadic period above 4 occurs at all. Spatial periods 1 and 2 occur once each for every p. Spatial period 4 occurs only at p=8, with two spatial rotation classes in the single labeled temporal eight-cycle. Direct weight checks give the assertions above.

This reads all 22,369,620 states across the 12 maps. It is a time-periodic spatial test for the seam clocks, distinct from [short-time random survival](https://github.com/eliottcassidy2000/math/commit/764392b5cc9073fc8ac5790cb95c346345748bb4) and from the temporal center of the named isolated seed.

## Runnable certificate

```js
function spectrum(p){
 const W=1<<(2*p),M=W-1,seen=new Uint8Array(W),entry=new Int32Array(W);const gate=(x)=>{for(let h=p;h>=1;h--)x=(x^(x>>1|x>>2))&((1<<(2*h-1))-1);return x;};
 const f=x=>((x<<1)&M)|((x>>(p-1)&1)^gate(x<<1));
 const spec={},odd={},all=[];
 for(let a=0;a<W;a++)if(!seen[a]){let z=a,k=0;while(!seen[z]){seen[z]=1;entry[z]=k++;z=f(z);}
 if(seen[z]===1){const d=k-entry[z];spec[d]=(spec[d]??0)+1;
  if(!(d&(d-1))){
   let x=z,y=0n;for(let j=0;j<d;j++){if(x&1)y|=1n<<BigInt(d-1-j);x=f(x);}
   const orig=y,mask=(1n<<BigInt(d))-1n;let good=true,per=0;
   for(let t=1;t<=p;t++){let v=y,par=0;while(v){v&=v-1n;par^=1;}if(!par){good=false;break;}
    y=(((y<<1n)&mask)|(y>>BigInt(d-1)))^(y|(y>>1n)|((y&1n)<<BigInt(d-1)));
    if(y===orig&&!per)per=t;}
   if(good){if(y!==orig)throw Error([p,d,orig]);odd[d]=(odd[d]??0)+1;all.push({d,x:orig.toString(16),per});}
  }
 }
 z=a;while(seen[z]===1){seen[z]=2;z=f(z);}
 }
 return {p,spatialCycles:Object.values(spec).reduce((a,b)=>a+b,0),spatialDyadic:Object.entries(spec).filter(([d])=>!(+d&(+d-1))),odd,all};
}
const expected=[2,2,3,6,5,4,9,9,7,11,4,18];
for(let p=1;p<=12;p++){const r=spectrum(p);if(r.spatialCycles!==expected[p-1]||r.spatialDyadic.some(([d])=>+d>4))throw Error([p,r]);console.log(r);}
```
