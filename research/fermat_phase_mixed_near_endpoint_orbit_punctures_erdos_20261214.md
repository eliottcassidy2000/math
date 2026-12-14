# A near-endpoint puncture ladder for the mixed Fermat quotient

The [physical endpoint and lag-28 cycle proof](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md) give the upper ceiling 68,400 errors with both prime banks. Here keep all 2521 slots and the original twelve marked 274177 slots. Count deliberately omitted large slots, including the constant slot 0. This differs from the large-prime-only lag-14 problem.

* At **68,399** errors one can omit **9** slots, and no more than **10** are possible.
* At **68,400−10q** errors for (q=1,\ldots,6), one can omit **64q+3**, and no more than **64q+4** are possible. In particular at **68,340** errors the bracket is **387–388** omissions.

The ceiling gives each lag-28 edge a reserve (B=136802-(2s+1)). Omitted nonconstant slots consume at least 20 edge units each and there are 64 edges, so the capacity upper bound is (1+\lfloor64B/20\rfloor). At one error below the ceiling the reserve is 3. Two four-slot rotation suborbits give eight nonconstant columns of weight 22 each, with 56 critical edges loaded three times, four loaded twice, and four untouched. The list below includes the free constant slot.

For the second claim, a full orbit under multiplication by 4 loads every lag-28 edge equally. Each weight-20 orbit contributes 20 units at every edge. Combine (q) full orbits with the endpoint pair of disjoint nonzero deletions and slot 0. The lag-28 condition follows by construction. Other lags are checked separately; this matters because the low lag-8 and lag-12 margins cannot be replaced by a simple total deletion bound. Cross-residue pairs can use at least 1211 small-prime separations. The check below tests all unordered large pairs with exactly that credit on different CRT residues, and zero on matching residues.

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



const p=274177,S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const V=Array.from({length:64},(_,i)=>bits(p,128,i+8,S));
const g=(i,k)=>(V[i][k>>5]>>>(k%32))&1;
const dist=(i,j)=>V[i].reduce((a,x,l)=>a+pop(x^V[j][l]),0);
const marked=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const bundles=[[431],[431,597],[431,597,875],[431,597,875,1187],[431,597,875,1187,3641],[431,597,1187,3641,4070,11701]];
const eight=[130825,141056,143352,133121,42291,56710,231886,217467];
function check(slots,s){
 if(new Set(slots).size!==slots.length||slots.some(k=>marked.includes(k)))throw Error("duplicate/marked");
 let margins=[Infinity,Infinity,Infinity,Infinity];
 for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
   const r=(j-i)%4,credit=r?1211:0;
   const d=dist(i,j)-slots.reduce((a,k)=>a+(g(i,k)^g(j,k)),0)+credit;
   margins[r]=Math.min(margins[r],d-2*s-1);
 }
 if(margins.some(m=>m<0))throw Error("distance "+margins);
 return [s,slots.length,margins];
}
console.log(check([0,...eight],68399));
for(let q=1;q<=6;q++){
 const slots=[0,257,95373];
 for(let k of bundles[q-1])for(let j=0;j<64;j++,k=k*4%p)slots.push(k);
 console.log(check(slots,68400-10*q));
}
```
