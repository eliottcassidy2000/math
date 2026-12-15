# All-precision Gilbreath carry histogram at any interval width

Hardy's [two-polynomial count](https://github.com/eliottcassidy2000/math/blob/592711e6278608256dfbee2d1768069452e1707a/research/gilbreath_all_precision_carry_histogram_two_polynomials_20261215.md) is fast when the strip width is a power of two. There is a finite-state count for *every* width B, using only its binary digits. Unlike the closed two-polynomial formula it also extends to an arbitrary specified regular language of starting addresses.

## Eight carry states and a minimum for each state

At dyadic depth N=2^k, mark the start a, the Pascal offset v, the row u, and the physical site x=a+v. Require 0≤a<B and 0≤v≤u<N. The surcharge of (u,x) is the minimum number of Kummer borrows in u−v over all legal (a,v). At modulus 2^s a site of surcharge j consumes max(0,s−1−j) bits in the named bank. This is the [shared-site definition](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md); the conversion from binomial valuations to borrows is [Kummer's theorem](https://ericrowland.github.io/papers/The_number_of_nonzero_binomial_coefficients_modulo_p%5Ealpha.pdf).

Scan the bits from least to most significant. Freeze the input bits of u and x for the moment. A hidden history has only three carry flags: c for a+v, b for u−v, and h for (B−1)−a. Keep the minimum accumulated Kummer borrow count for each of the eight possible triples (c,b,h); unreachable states have cost infinity. Initially only (0,0,0) has cost zero. At each bit, try the four choices of hidden bits a_i,v_i. If the sum bit of a_i+v_i+c does not equal x_i discard the choice. Otherwise its carry is the new c; the signs of u_i−v_i−b and (B−1)_i−a_i−h respectively give the new b and h. Add the new b to the path cost and minimize for each target triple. Induction on the prefix length shows this computes the exact eight minima: a discarded history at the same state cannot improve any continuation.

Now let u_i,x_i vary, but keep a count of prefixes of (u,x) for each **entire eight-entry minimum vector**. If two prefixes give the same vector they have identical transition functions, so add their multiplicities. Above bit k−1 force the u bits to zero. One padded bit above the larger input width is enough to represent every possible address. At the end, use only the entry (0,0,0); its cost is the sought surcharge, and an infinite value means no legal address. This counts each (u,x) once, not each representation by a start and offset. Counting only minimum values without remembering the other flags, or summing all hidden paths, does not establish the result.

If L bits are scanned, each finite entry is in 0,…,L. Thus there are at most (L+2)^8 vectors, eight entries per vector, a bounded number of transitions per input-bit pair, and O(L(L+2)^8) arithmetic operations, with exact integer counts. This is an upper bound, not a fitted complexity. A proof-level extension replaces the comparison (B−1)−a by any given deterministic least-significant-digit automaton accepting exactly the allowed starts (with the chosen padding). With r states it uses a 4r-entry minimum vector. Examples include bounded arithmetic progressions or any finite collection of marked starts represented by a trie. This computes a histogram for a supplied set; it does not establish the optimal set.

## Replay and new widths

Against explicit window minimization, the recurrence matched 182 depth/width pairs through k=7 and width 35. At N=32 the histogram coefficients (borrow cost 0,1,…) are:
- B=3: (447,90,46,9);
- B=5: (572,66,18);
- B=7: (672,45,3).

For example, B=3 needs 583 sites and 1,567 bits modulo 16; modulo 32 all 592 sites enter and the bit budget is 2,159. The same recurrence computed the width-333 strip at N=2^20, merging to 675 final minimum vectors instead of visiting the physical sites individually. This is a formal signed-correction budget, not a claim on sign distribution, scattered-start optimality, or the unit wall from 2.

```js
function hist(k,B){
 if(!Number.isSafeInteger(B)||B<1) throw Error("positive safe-integer width");
 const L=1+Math.max(k,Math.floor(Math.log2(B-1||1))+1), inf=L+1;
 let cur=new Map([["0,"+Array(7).fill(inf).join(","),1n]]);
 for(let i=0;i<L;i++){
  const next=new Map(), z=Math.floor((B-1)/2**i)%2;
  for(const [key,n] of cur){
   const d=key.split(",").map(Number);
   for(let u=0;u<=(i<k?1:0);u++)for(let x=0;x<2;x++){
    const f=Array(8).fill(inf);
    for(let s=0;s<8;s++)if(d[s]!==inf)for(let a=0;a<2;a++)for(let v=0;v<2;v++){
      const j=a+v+(s&1);if((j&1)!==x)continue;
      const c=j>>1, b=+(u-v-((s>>1)&1)<0), h=+(z-a-((s>>2)&1)<0);
      const t=c+2*b+4*h;f[t]=Math.min(f[t],d[s]+b);
    }
    const to=f.join(",");next.set(to,(next.get(to)||0n)+n);
   }
  }
  cur=next;
 }
 const out=Array(k+1).fill(0n);
 for(const [key,n] of cur){const t=Number(key.split(",",1)[0]);if(t!==inf)out[t]+=n;}
 while(out.length>1&&out.at(-1)===0n)out.pop();
 return {out,states:cur.size};
}
function brute(k,B){
 const N=2**k,P=Array.from({length:N},(_,i)=>i.toString(2).replaceAll("0","").length),out=Array(k+1).fill(0n);
 for(let u=0;u<N;u++)for(let x=0;x<u+B;x++){
  let d=k+1;for(let v=Math.max(0,x-B+1);v<=Math.min(u,x);v++)d=Math.min(d,P[v]+P[u-v]-P[u]);
  out[d]++;
 }while(out.length>1&&out.at(-1)===0n)out.pop();return out;
}
let checked=0;
for(let k=0;k<=7;k++)for(let B=1;B<=Math.min(35,2**(k+1)+3);B++){
 const a=hist(k,B).out,b=brute(k,B);if(a.join(",")!==b.join(","))throw Error([k,B,a,b]);checked++;
}
for(const [k,B] of [[5,3],[5,5],[5,7],[10,13],[20,333]]){const {out,states}=hist(k,B);console.log(k,B,out.map(String),states);}
console.log({checked});
```
