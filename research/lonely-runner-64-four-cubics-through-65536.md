# A four-cubic bank through 65,536, keeping the first two patterns literal

The fixed offsets **(1,2), (1,4), (1,6), (4,22)** repair every singleton-zero sign word at every primitive 64th root in every odd prime characteristic through 65,536. Moreover they work in all characteristics in the 29 residue classes handled by the short-packet norm decomposition. The two statements leave unbounded primes in classes 1,31,63 open for this fixed bank. Keeping (1,2),(1,4) fixed, four cubics are sharp on this range by the [all-single-replacement exclusion through 7937](https://github.com/eliottcassidy2000/math/blob/c22fe000c05f4e9b1f86639f80a12b4605d9b32b/research/lonely-runner-64-original-three-cubic-bank-first-failure-7937.md). There is no claim that a different unrestricted bank of three fails, nor any continuous inequality claim.

The finite verification checks 610 primes in the three residual classes and 2,123,310 singleton-zero twisted translation representatives (at one marked root per field). It transports the offsets across all odd root powers, not just roots in the base field. In the other classes, the [exact packet norm reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/47ce8c645df18329266d6fecddb4ef7655c871e1/research/lonely-runner-cubic-64-bank-uniform-29-prime-classes.md) leaves the same 30 characteristics and 8,749,056 (packet root, mask) pairs. Checking all of those with the four offsets succeeds. The choice came from recording the bad pairs of additional patterns under the first two fixed checks; 774 two-pattern extensions survive in the residual prime range before the packet check.

The different quantifier from the [all-characteristic adaptive cubic theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/83a8e1c64e9b250481f1b4947ca8d8bd1587a6c2/research/lonely-runner-64-adaptive-cubic-all-characteristics.md) is essential: a field, root and mask can all vary, but these four physical tests may not.

## Replay

Use the existing packet verification script with test(p,m,[[1,2],[1,4],[1,6],[4,22]]) on the norm exceptions. For the other classes:

```javascript

const twist=(m,a)=>(m>>>a)|(~m<<(32-a)), mod=(a,p)=>(a%p+p)%p;
function generic(p,d){
 let n=2;const pow=(a,k)=>{let v=1;for(;k;k>>=1,a=a*a%p)if(k&1)v=v*a%p;return v};while(pow(n,(p-1)>>1)!==p-1)n++;
 const mul=([a,b],[c,d])=>[(a*c+n*b*d)%p,(a*d+b*c)%p];
 const P=(a,k)=>{let v=[1,0];for(;k;k>>=1,a=mul(a,a))if(k&1)v=mul(v,a);return v};
 let z;
 if(d===1){for(let a=2;!z;a++)if(pow(a,32)===p-1)z=[a,0]}
 else for(let j=2;!z;j++){const x=P([j%p,Math.floor(j/p)+1],(p*p-1)/64),v=P(x,32);if(v[0]===p-1&&v[1]===0)z=x}
 const w=[[1,0]];for(let j=1;j<32;j++)w.push(mul(w.at(-1),z));
 const tt=[0,1].map(j=>w.reduce((s,x)=>s+x[j],0)*((p+1)>>1)%p);
 const tab=Array.from({length:2},()=>[new Uint16Array(65536),new Uint16Array(65536)]);
 for(let k=0;k<2;k++)for(let b=1;b<65536;b++){const u=b&-b,i=k*16+31-Math.clz32(u);for(let j=0;j<2;j++)tab[k][j][b]=(tab[k][j][b^u]+w[i][j])%p;}
 const [A,B]=tab, G=new Map();for(let b=0;b<32768;b++){const k=B[0][b]+p*B[1][b];if(!G.has(k))G.set(k,[]);G.get(k).push(b)}
 const isZero=m=>[0,1].every(j=>(A[j][m&65535]+B[j][m>>>16])%p===tt[j]);
 const bank=Array.from({length:16},(_,i)=>[[1,2],[1,4],[1,6],[4,22]].map(([a,b])=>[a*(2*i+1)%32,b*(2*i+1)%32]));
 const shift=new Int32Array(32);let count=0;
 for(let a=0;a<65536;a++)for(const b of G.get(mod(tt[0]-A[0][a],p)+p*mod(tt[1]-A[1][a],p))??[]){
  const m=a|(b<<16);let ok=true;for(let s=1;s<32;s++){let x=twist(m,s);shift[s]=x;if(x<0)x=~x;if(x<m){ok=false;break}};
  if(!ok)continue;count++;
  for(let i=0;i<16;i++)if(bank[i].every(([a,b])=>isZero(m^shift[a]^shift[b])))return {p,z,count,bad:[m>>>0,2*i+1]};
 }
 return {p,z,count,bad:null};
}

const cap=65536, comp=new Uint8Array(cap+1), tests=[];
for(let p=2;p<=cap;p++)if(!comp[p]){
 if([1,31,63].includes(p%64))tests.push(generic(p,p%64===1?1:2));
 for(let j=p*p;j<=cap;j+=p)comp[j]=1;
}
if(tests.length!==610||tests.some(x=>x.bad)||tests.reduce((s,x)=>s+x.count,0)!==2123310)throw Error("verification");
```
