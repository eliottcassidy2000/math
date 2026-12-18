# A 21-chunk selector for all 32 marked histograms

The [exact 32-histogram selector](https://github.com/eliottcassidy2000/math/blob/91a6ad75f58b500e430ddf2978ff8b89e43bab76/research/gilbreath-hardy-exact-square-cube-histogram-repunit-selector.md) uses a full 64-by-2 slab. For the same modulus, all 195 residues and all sixteen shifts, **21 total chunks** suffice instead of 135. The histogram values themselves are different from the older construction; every one of the 32 histograms is fixed across the new bank as well.

## Factoring a radix digit into smaller selectors

Use the same coarse toggles, taking (1,2) to (8,16) in each of two adjacent chunk pairs, producing the three classes mod 63. Inside one class only 65 addresses are needed, because 4095/63=65. Write U=0,...,64 in binary. For bit d from 0 to 6 reserve just two slots: one of phase floor(d/6) mod 2 and one of the opposite phase. Keep their unordered chunk contents {0, 2^(d mod 6)}. Put the nonzero chunk in the distinguished first phase iff the bit is one. Its difference from the zero choice is
```
(1−64) 64^a 2^d mod 4095,
```
where a is the slot-block offset. Thus the seven bits replace the 128-chunk slab by fourteen chunks, seven in each phase. Within a coarse class the difference over the entire bank is (1−64)64^a U, which hits all 65 addresses exactly once.

More generally a base-B digit (B=b^6) can be split into six base-b choices. For each active subdigit at phase i, reserve the b chunk values 0,b^d,...,(b−1)b^d with one slot at phase i and the b−1 remaining slots at phase i+1 mod j. Give the chosen value to the first slot. This preserves the chunk histogram and changes the residue by (1−B)B^a times the chosen subdigit contribution. To hit a coset of size m/G, only ceil(log_b(m/G)) subdigit switches are needed, not a full word of length j in base B. Physical slots must still be packed at their required phases; unused positions may be fixed.

## Full concrete replay

There are two frozen suffix chunks (1,0), four toggle chunks, fourteen active slab chunks, and a fixed leading chunk 21. The new slab sum is 64, so changing the leading value from 1 to 21 restores the desired class mod 21. For all sixteen shifts the largest suffix value is 295<4096, so every carry remains below the slab. Chunk permutation fixes both base-4 and base-8 chunk histograms since 64=4³=8². The coarse toggles preserve both as before. The lower end is odd and the leading length is fixed. This is deliberately balanced address coverage, not a claim about uniformity on the entire fiber or about prime realization.

```js
const B=64n,m=4095n;
const A=[0,1,21,27,34,40,60,72], C=[0,1,22,25,36,39,60,72];
const H=[...A.map(x=>2*x),...C.map(x=>150+2*x)],slot=[[],[]];
for(let d=0;d<7;d++){
 const phase=d>=6?1:0;
 slot[phase].push([d,true]);slot[1-phase].push([d,false]);
}
const bank=[];
for(let t=0;t<3;t++)for(let U=0;U<65;U++){
 const C=[1,0];for(let i=0;i<2;i++)C.push(...(i<t?[8,16]:[1,2]));
 for(let h=0;h<7;h++)for(let i=0;i<2;i++){
  const [d,chosen]=slot[i][h],bit=Boolean(U>>d&1);
  C.push(bit===chosen?1<<(d%6):0);
 }
 C.push(21);
 const N=C.reduceRight((z,x)=>z*B+BigInt(x),0n);
 if(C.length!==21)throw Error("length");
 bank.push({t,U,N,cs:Number(N%m)});
}
const hist=(x,b)=>{const r=Array(Number(b)).fill(0);for(;x;x/=b)r[Number(x%b)]++;return r.join();};
const wheel=Array.from({length:4095},(_,x)=>x)
 .filter(x=>[3,5,7,13].every(p=>H.every(h=>(x+h)%p!==0)));
if(wheel.length!==9||new Set(bank.map(x=>x.cs)).size!==195||
 bank.some(x=>x.cs%21!==8||x.N%2n!==1n)||H.some(x=>x+1>=4096))throw Error("bank");
for(const x of H)for(const b of [4n,8n])
 if(new Set(bank.map(e=>hist(e.N+BigInt(x),b))).size!==1)throw Error("hist");
if(wheel.some(x=>!bank.some(e=>e.cs===x)))throw Error("wheel");
```
