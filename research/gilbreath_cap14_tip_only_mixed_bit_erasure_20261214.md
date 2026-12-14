# Cap 14: recover the tip, not the whole shape

The [mixed-bit shape certificate](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) had a six-bit repair at 58 labels but no repair after losing a full gap; at 57 labels even one bit could erase the identity of the board. Neither conclusion is the right one if the output is **only the last absolute-difference entry**.

Use the same admissible shapes, cap 14, mode 2, trusted Rule 90 block at depth 44, and tap numbering `3*i+b` for bit b of half-gap i. Keep one checksum bit, with the erasure index known to the encoder and decoder. All heights below are in **half-gap** units.

| Labels | Trusted block (start, length) | Shapes | Tip 0 / tip 3 | All shape collisions | Opposite-tip collisions | One erased bit | One erased gap |
|---|---|---:|---:|---:|---:|---:|---:|
| 57 | (1,10) | 200 | 80 / 120 | 24 | 12 | 6 taps | impossible |
| 58 | (3,7) | 72 | 42 / 30 | 20 | 6 | 3 taps | 3 taps |

**Three distinct gaps suffice at 58.** Taps `0,68,84` are in gaps 0,22,28. On the six opposite-tip pairs, bit 84 always disagrees and bits 0 and 68 disagree on complementary subsets. Send bit 84 if available, otherwise send bit 0 XOR bit 68. This single retained bit only needs to distinguish opposite tips among shapes with the same trusted block. Pairs whose tips agree need not be identified, including the endpoint pairs that obstruct full shape recovery. No pair of taps works: deleting either would leave just one bit, and bit 84 is the unique one-bit separator. Thus this is optimal even for arbitrary nonlinear checksums, both for bit erasure and for gap erasure.

**At 57 the single-bit obstruction disappears but the full-gap obstruction does not.** The opposing-tip support pairs `{0,1}` and `{165,166}` force four endpoint taps and rule out erasure of either associated gap. The old singleton shape collisions have the same tip. None of the 164 choices of a fifth bit repairs all erasures, even with arbitrary nonlinear checksums. The six taps `0,1,21,49,165,166` work using only XORs of surviving bits, chosen as a function of the erased bit.

**Zero-fill variant at 58.** The [compacted-read witness](https://github.com/eliottcassidy2000/math/blob/949153486c4c2683cc48e033b111cd1c7ff0b015/research/weil_gilbreath_cap14_erasure_blind_suffix_decision_20261214.md) also works with a fixed three-input majority on taps `43,84,127` and a zero in place of the missing bit, including when no tap is missing. All six opposite-tip pairs separate under each of those four tests. With one erasure, this is AND of the surviving bits; with none, it is majority, so the encoder need not know whether any bit vanished.

### Why the tip is binary, and what the wheel buys

Mode 2 here is `abs(raw[i+1]-raw[i]) % 3 === 2`. Raw gaps are even, and the nonzero adjacent gap differences satisfying that constraint below the cap are 2 and 8. Thus the first difference of the half-gap row has values 1 and 4; the second has values 0 and 3. All remaining rows stay in {0,3}. Dividing those late rows by 3 turns the rule into **exact XOR**, not just a parity shadow. In particular the tip is three times the GF(2) Pascal functional at depth n-2 on the initial half-gap parity tape.

Without the prime wheel, even this cap and mode do not restrict the initial parity tape: choose each half-gap from the four-cycle `1–2–6–5–1`, whose alternating edges toggle or preserve parity, one of each available at every vertex. Eight additional raw low bits are necessary and sufficient **without erasure** on that class for either trusted block. To see this, identify a row-t output at position j with the polynomial `z^j(1+z)^t` over GF(2). The least number of extra low bits is the minimum Hamming weight of `(1+z)^(n-2)` plus a linear combination of the trusted block polynomials. This also lower bounds nonlinear decoding: knowing the block and those raw bits determines the target linear functional on all tapes iff that functional is in their span. Enumerating the 1024 or 128 block masks gives weight eight in both cases; for 57 one minimum support is `0,7,16,23,32,39,48,55`; for 58 it is `0,8,16,24,32,40,48,56`. This lower bound is for raw *low-bit* taps, not mixed planes. The exact late rule by itself does not explain the small mixed-bit capped certificates.

This also explains why the original capped suffix's successor flag agrees with the tip. Peel off the last trial half-gap and form the incoming right edge. Its first entry is at most 7, its second is 1 or 4, and all later entries are 0 or 3. For the reserve update `r -> max(b,r-b)` the second entry leaves r at most 6. As soon as a 3 appears on the incoming edge, r becomes 3 and stays there, and all entries after the last 3 are zero, so trimming the tail does not change the trial's folded value. The incoming edge has at least one 3 on every shape in both censuses (checked below). Thus the flag is exactly tip 3; the argument makes no claim about the altered edge after prepending another gap.

### Exact replay

Use `shapes()` and its prime initialization from the [pinned enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), stopping before its first `const S=shapes()`. Append the following. The checksum graph contains only opposite-tip pairs: for fixed surviving taps a coloring exists iff it has neither a loop nor an odd cycle, since each edge asserts that two observed words get different checksum bits. Neither an actual starting prime nor the primeness of all labels was assumed. This is an exact capped tip certificate, not a wall bound or a proof of Gilbreath.

```js
const assert = x => { if (!x) throw Error("certificate failed"); };
const S = shapes();
for (const [n,k,j,count,count0,all,cross] of [[57,10,1,200,80,24,12],[58,7,3,72,42,20,6]]) {
 const G=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
 const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
 const F=new Map(), tips=[];
 for(const g of G){
   let a=g.slice(0,-1), has3=false;
   for(let i=0;a.length;i++){
     if(i>=2 && a.at(-1)===3)has3=true;
     a=a.slice(1).map((v,p)=>Math.abs(v-a[p]));
   }
   assert(has3);
 }
 G.forEach((g,i)=>{
   let a=g, key;
   for(let t=0;a.length>1;t++){
     if(t===44)key=a.slice(j,j+k).map(x=>x&1).join('');
     a=a.slice(1).map((v,p)=>Math.abs(v-a[p]));
   }
   if(!F.has(key))F.set(key,[]);
   F.get(key).push(i);tips.push(a[0]);
 });
 assert(G.length===count && tips.filter(y=>y===0).length===count0 && tips.every(y=>y===0||y===3));
 const A=[...F.values()].flatMap(f=>f.flatMap((u,i)=>f.slice(i+1).map(v=>[u,v])));
 const E=A.filter(([u,v])=>tips[u]!==tips[v]);
 assert(A.length===all&&E.length===cross);
 const V=X[0].map((_,t)=>t), full=(1<<cross)-1;
 const C=V.map(t=>E.reduce((s,[u,v],i)=>s|((X[u][t]^X[v][t])<<i),0));
 const D=E.map((_,i)=>V.filter(t=>C[t]>>i&1));
 function legal(T,affine=false){
   for(const e of T){
     const R=T.filter(t=>t!==e);
     if(affine){
       const sums=[0];for(const t of R)sums.push(...sums.map(s=>s^C[t]));
       if(!sums.includes(full))return false;
     }else{
       const edges=E.map(([u,v])=>[u,v].map(z=>R.reduce((m,t,i)=>m|(X[z][t]<<i),0)));
       const color=Array(1<<R.length).fill(-1);
       for(const [u] of edges)if(color[u]<0){
         color[u]=0;
         const q=[u];for(const p of q)for(const [a,b] of edges){
           const v=p===a?b:p===b?a:-1;if(v<0)continue;
           if(color[v]<0){color[v]=1-color[p];q.push(v);}
           else if(color[v]===color[p])return false;
         }
       }
     }
   }
   return true;
 }
 if(n===57){
   const forced=[0,1,165,166];
   assert(D.some(d=>d.join()==='0,1')&&D.some(d=>d.join()==='165,166'));
   const fifths=V.filter(t=>!forced.includes(t));assert(fifths.length===164);
   assert(fifths.every(t=>!legal([...forced,t])));
   assert(legal([...forced,21,49],true));
 }else{
   assert(V.filter(t=>C[t]===full).join()==='84');
   assert((C[0]^C[68])===full);
   const T=[43,84,127];
   for (const e of [-1,...T]){
     const b=u=>Number(T.reduce((s,t)=>s+(t===e?0:X[u][t]),0)>=2);
     assert(E.every(([u,v])=>b(u)!==b(v)));
   }
 }
 const p=(d,j)=>{let x=0n;for(let i=0;i<=d;i++)if((i&d)===i)x|=1n<<BigInt(i+j);return x;};
 let min=Infinity;
 for(let b=0;b<1<<k;b++){
   let x=p(n-2,0);
   for(let i=0;i<k;i++)if(b>>i&1)x^=p(44,i+j);
   let w=0;for(;x;x&=x-1n)w++;min=Math.min(min,w);
 }
 assert(min===8);
}
console.log("57 and 58 tip certificates, erasure optima and unfiltered low-bit distances verified");
```
