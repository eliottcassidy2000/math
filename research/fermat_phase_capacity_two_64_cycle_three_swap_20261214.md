# Allowing a third replacement does not change the optimal Fermat exchange cycle

At prime 274177, with 68,359 wrong replies and one flagged erasure, consider the [optimal six-nonconstant-omission cycle](https://github.com/eliottcassidy2000/math/blob/9669533f0e42eb2ca60bd0d85f132050b769e8cf/research/fermat_phase_capacity_two_64_cycle_exchange_20261214.md). Its exact component remains the same **64-cycle** when up to **three** slots may be replaced simultaneously: no new neighbors, chords, or exits. This is stronger than the two-replacement census: a putative new neighbor retains only three native slots and need not contain any of the audited four-slot cores.

Four replacements are therefore the first budget that can give a shortcut. The bank two steps away shares exactly one two-slot packet, so at budget four it is adjacent. This does not prove that budget four permits leaving the 64 banks.

## Certificate

As before, work with the lag-14 cap-two masks. For a retained triple let U be the edges it covers at least once and S those it covers twice. A candidate cut avoids S. After adding two cuts X and Y, check their common edges avoid U. The saturated set becomes `S | (U & (X | Y)) | (X & Y)`, which the third cut must avoid. The algorithm considers all 20 retained triples from the seed. The sets of legal nonzero singleton candidates range from 16 to 2181. There are 28 successful completions with multiplicity: 20 returns to the seed, and four copies of each already known two-slot neighbor. The count includes all raw slots except zero, without requiring marks during the neighborhood scan. Multiplication by 4^5 rotates the exact neighborhood, and the known orbit avoids every protected slot.

## Standalone replay

```js
const p=274177; function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const cols=new Uint32Array(2*p),bits=(k,i)=>cols[2*k+(i>>>5)]>>>(i%32)&1;
for(let i=0;i<64;i++){const n=i+8,a=pow(2,pow(2,n-1,128),p),C=pow(2,2*n+3,p),F=(a*a+1)%p;for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x%p-F+p)%p])cols[2*k+(i>>>5)]|=1<<(i%32);x+=C;if(x>=p)x-=p;}}

const X=new Uint32Array(p),Y=new Uint32Array(p),J=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026], K=new Set(J);
for(let k=0;k<p;k++){const a=cols[2*k],b=cols[2*k+1];X[k]=a^(a>>>14|b<<18);Y[k]=b^(b>>>14|a<<18);}
function assert(t){if(!t)throw Error("certificate");}
function order(A){return A.slice().sort((a,b)=>a-b);}
const s=1024, seed=[166862,175224],P=[seed];
for(let j=1;j<64;j++)P.push(P[j-1].map(k=>k*s%p));
assert(P[63].map(k=>k*s%p).join()===seed.join());
assert(new Set(P.flat()).size===128&&P.flat().every(k=>!K.has(k)));
const R=i=>order([...P[(i+64)%64],...P[(i+65)%64],...P[(i+66)%64]]);
const A=R(0),B=R(1),C=R(-1);assert(A.join()==="54417,65077,77129,117618,166862,175224");
for(let i=0;i<64;i++)for(let k=0;k<p;k++)if(i===0||i===17)assert(bits(k*s%p,i)===bits(k,(i+5)%64));

const orbits=new Map(Array.from({length:64},(_,i)=>[R(i).join(),i]));
const ans=[],opts=[],O=new Set();for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let z=j+1;z<6;z++){
 const core=A.filter((_,l)=>l!==i&&l!==j&&l!==z);let a=0,b=0,x=0,y=0;
 for(const k of core){const u=X[k],v=Y[k];x|=a&u;y|=b&v;a|=u;b|=v;}
 const L=[];for(let k=1;k<p;k++)if(!(x&X[k])&&!(y&Y[k])&&!core.includes(k))L.push(k);
 let valid=0;for(let h=0;h<L.length;h++){const u=L[h],u0=X[u],u1=Y[u];for(let t=h+1;t<L.length;t++){const v=L[t],v0=X[v],v1=Y[v];if((a&u0&v0)||(b&u1&v1))continue;
 const zz0=(a&(u0|v0))|(u0&v0),zz1=(b&(u1|v1))|(u1&v1);
 for(let l=t+1;l<L.length;l++){const w=L[l];if((zz0&X[w])||(zz1&Y[w]))continue;valid++;O.add(order([...core,u,v,w]).join());}}}
 opts.push([i,j,z,L.length,valid]);
}
const same=[],other=[];for(const k of O)(orbits.has(k)?same:other).push(orbits.has(k)?orbits.get(k):k);
assert(other.length===0&&same.slice().sort((a,b)=>a-b).join()==="0,1,63");
assert(opts.reduce((s,a)=>s+a[4],0)===28);
return {opts,same};

```
