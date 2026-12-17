# At least 35 deep odd drivers in each class modulo 256

On every actual right edge from prime **150,183,433** onward, and also on arbitrary positive-integer completions of that precise starting prefix, there are **at least 35 odd drivers at depths at least 8,388,608 in each named class modulo 256**. The total depth charge is still at least 16,055 by the [unrestricted shifted weight audit](https://github.com/eliottcassidy2000/math/blob/35c55b9abeb172349f3e93684cfe26901af2d2be/research/gilbreath-prime2-deep-dyadic-difference-weight-anchor.md); 35·256 is a different guarantee about where that charge lies. The two numbers should not be added. This is a weighted named-address analogue of the [at-least-one theorem for named classes mod 2,048](https://github.com/eliottcassidy2000/math/blob/5d017de724016923e28459a716c6e3b6a92969bf/research/gilbreath-prime2-named-pascal-degrees-deep-2048-odd-drivers.md).

## Same shift, keep the low address of each parity charge

Take D=2^23, P=2^15 and apply low Pascal inversion on the aligned block in the fixed beginning of row D's parity. Its r-th transformed bit equals the XOR of original odd-driver bits at indices D+vP+r with v in the appropriate high-digit subset. Consequently a one in class r forces an odd driver at ≥D with low address r modulo P; different r have disjoint witnesses. Because D is a multiple of 256 and P, retaining r modulo 256 tells which class each witnessed contribution occupies. Each block alignment yields a packed P-bit word of these forced addresses.

The computation below checks all P alignments and every one of the 256 residue classes in each. For a fixed alignment and low packed word j, accumulate horizontally over j,j+8,j+16,… across the P-bit word; a bit-sliced binary counter retains 32 separate class counts. To find the minimum, start with all 32 possible class bits, then keep those with digit zero at the highest differing counter bit, until all remaining counts are equal. Periodic direct counts independently verify each word's minimum.

The worst alignment is 12,693 and one worst low address is 245, with 35 distinct forced addresses mod 32,768 in that class. This is the minimum of the *certificate*, not an example of an actual right edge with only 35 drivers there. A parallel scan with 2,048 named classes instead returns zero at one alignment and address for this particular certificate; that does not contradict the earlier theorem at its different depth and prefix.

## What a lane loss can cost

If up to k of the 256 lanes are set aside, the remaining deep driver mass is at least

    max(35(256−k), 16055−128k).

The first term counts every retained lane. For the second, a lane contains just 128 low addresses in the P-bit observation, so dropping a lane can delete at most 128 of the *certified* odd witnesses; no upper bound on its true driver count is used. For example, ignoring 64 lanes still leaves at least 7,863 certified odd drivers at depths D or greater. This is an observation-margin fact, not a bound on the actual next gap, and says nothing about drivers deeper than its cutoff.

## Exact replay

```js
function namedAnchor(Ds,P){
 const D=Math.max(...Ds),N=D+2*P-1, X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((X>>4)+1),b=new Uint8Array(N);
 const mark=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 let n=0,last=3;const at=new Map(Ds.map(d=>[d+2*P-1,d])),ends={};
 for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){b[n++]=((p-last)>>1)&1;last=p;if(at.has(n))ends[at.get(n)]=p;}
 if(n!==N)throw Error("cap");
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const tr=u=>{for(let d=1;d<u.length;d*=2)for(let j=0;j<u.length;j++)if(j&d)u[j]^=u[j^d];return u;};
 const out=[];
 for(const d of Ds){
  const g=Uint8Array.from({length:2*P-1},(_,i)=>b[2*P-2-i]^b[d+2*P-2-i]);
  const A=tr(g.slice(0,P)),W=new Uint32Array(P/32);A.forEach((x,i)=>W[i>>>5]|=x<<(i&31));
  const groups=[256,2048],best=groups.map(()=>[Infinity,-1,-1]),checks=new Int32Array(8);
  for(let s=0;s<P;s++){
   for(let i=0;i<groups.length;i++){
     const g=groups[i], stride=g/32;
     for(let j=0;j<stride;j++){
       checks.fill(0);
       for(let z=j;z<W.length;z+=stride){let y=W[z];for(let h=0;y;h++){const w=checks[h];checks[h]=w^y;y=w&y;}}
       let mask=-1,v=0;for(let h=7;h>=0;h--){const z=mask&~checks[h];if(z)mask=z;else v+=1<<h;}
       const r=j*32+31-Math.clz32(mask&-mask);
       if(v<best[i][0])best[i]=[v,s,r];
       if(s%4093===0){let vv=Infinity;for(let j2=0;j2<32;j2++){let c=0;for(let z=j;z<W.length;z+=stride)c+=W[z]>>>j2&1;vv=Math.min(vv,c);}if(v!==vv)throw Error("bit-slice");}
     }
   }
   if(s%4093===0||s===P-1){const u=tr(g.slice(s,s+P));for(let i=0;i<P;i++)if(u[i]!==((W[i>>>5]>>>(i&31))&1))throw Error("sliding");}
   if(s===P-1)break;
   const hi=((W.at(-1)>>>31)^g[s]^g[s+P])&1;
   for(let i=0;i<W.length-1;i++)W[i]^=(W[i]>>>1)|(W[i+1]<<31);
   W[W.length-1]=((W.at(-1)^(W.at(-1)>>>1))&0x7fffffff)|(hi<<31);
  }
  out.push({D:d,P,N:d+2*P-1,prime:ends[d],groups,best});
 }
 return out;
}
const got=namedAnchor([1<<23],32768);
const want=[{"D":8388608,"P":32768,"N":8454143,"prime":150183433,"groups":[256,2048],"best":[[35,12693,245],[0,54,983]]}];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
```
