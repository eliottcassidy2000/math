# Exact sparse prime-wall audit through 99,999,989

The [word-parallel right-edge audit](https://github.com/eliottcassidy2000/math/blob/8dbcd193f68d1d90267ef5d81b87a40ed8351147/research/gilbreath-actual-prime-reset-packed-pascal-tail.md) stores and updates the binary tail. It can instead **discard the entire tail**. Its exact cells, once binary, are ordinary Lucas reads of the stored source half-gap parity tape. Use them only when a hot carry actually needs one, or when checking an inequality needs a few more positive cells.

With this method both terminal-reset conditions and the resulting wall height pass at **every append depth 2 through 3,001,133**, ending at actual prime **49,999,991**. In this entire run the last nonbinary half-height never went farther than **161** interior cells from the prime end. No reset check had to read beyond cell **170** from that end. These are measured finite bounds, not an assumption of the algorithm and not a uniform estimate.

## Exact sparse invariant

At the current odd prime p_d, write a_j for the half-height of right-edge row j+1, with j=0,…,d−2. Number the raw half-gap parities G so G[d−1] is the final half-gap parity at p_d. Since |x−y|≡x+y mod 2, for every j
```
a_j mod 2 = XOR_{s⊆j} G[d−1−j+s].
```
Here s⊆j means a binary submask. It follows by Lucas's theorem, or by factoring (1+X)^j over F₂. Store the exact entries through the last a_j>1; all later entries are binary by induction and are therefore obtained exactly by the displayed read. This does not reduce any hot value mod 2.

For appending q, start with v=(q−p_d)/2. Write v as the new edge entry, then set v=|v−a_j|. Continue until both the old hot part is exhausted and v≤1. Every subsequent cell stays binary, so no subsequent entry needs to be written or read. At the end of the old edge a binary carry yields wall |2v−1|=1. If the hot scan reaches the end ordinarily, check that carry directly.

## Checking both reset conditions without summing the discarded tail

The complete-interval inequalities for the old edge are
```
A ≥ v−1,            A ≥ 2a_j + Σ_(i<j)a_i − 1 for every j,
A = Σ a_j.
```
The first is the actual next-prime cutoff, the others are precisely the suffix inequalities. When a_j≤1 its inequality holds automatically; all other right sides are available from the stored hot part. Thus only the **largest required threshold** matters. Sum the stored prefix and add Lucas reads of the cold entries just until the partial sum reaches that threshold. Nonnegativity proves the complete sum would also meet it. If the tail is exhausted before that happens, the audit reports the exact failed inequality. It never extrapolates the density of ones.

If K is the largest number of exposed cells in one append, enumerating every submask for every j<K costs O(K^(log₂3)), since Σ_(0≤j<2^r)2^popcount(j)=3^r. Thus the audit depends on the *local* exposed widths, not the full triangle length. The prime-gap parity tape and two short integer buffers are the whole dynamical state. The sieve in this replay is deliberately ordinary. The remaining proof problem is an all-height argument for the reset inequalities or for prompt cooling; sparse exact evaluation does not furnish such a bound.

## Replay

```js
const r=(()=>{
function audit(N) {
 const C=new Uint8Array(N+1); const G=new Uint8Array(N+1);
 const A=new Int32Array(4096),B=new Int32Array(4096);let H=A,J=B;
 for(let p=2;p*p<=N;p++)if(!C[p])for(let q=p*p;q<=N;q+=p)C[q]=1;
 let p=3,d=1,t=0,peak=0,cmax=0,probes=0,terms=0,hotsteps=0;
 function bit(j){
   let x=0;probes++;
   for(let s=j;;s=(s-1)&j){x^=G[d-1-j+s];terms++;if(!s)break;}
   return x;
 }
 for(let q=5;q<=N;q+=2)if(!C[q]){
   const gap=(q-p)/2;
   let s=0,need=gap-1;
   for(let j=0;j<t;j++){if(H[j]>1)need=Math.max(need,s+2*H[j]-1);s+=H[j];}
   let k=t;while(s<need&&k<d-1)s+=bit(k++);
   if(s<need)throw Error(["reset",d,q,need,s]);
   cmax=Math.max(cmax,k);
   let v=gap,j=0,nt=0;
   while(j<d-1&&(j<t||v>1)){
     if(j>=H.length)throw Error(["hot capacity",d,j]);
     J[j]=v;if(v>1)nt=j+1;
     v=Math.abs(v-(j<t?H[j]:bit(j)));j++;
   }
   if(j===d-1&&v>1)throw Error(["height",d,q,v]);
   hotsteps+=j;peak=Math.max(peak,nt);
   G[d]=gap&1;d++;p=q;t=nt;[H,J]=[J,H];
 }
 return {p,d,peak,cmax,probes,terms,hotsteps};
}
return audit(50000000);
})();
if(r.p!==49999991||r.d!==3001133||r.peak!==161||r.cmax!==170
   ||r.probes!==12612147||r.terms!==97526946||r.hotsteps!==61436795)throw Error(JSON.stringify(r));
console.log(r);
```

## Packed 256-bit replay through (10^8)

A second implementation keeps only a fixed 256-bit parity window, not the full cold tail. In each word the XOR prefix gives the updated parity in a bounded number of shifts. A packed source tape remains available for Lucas fallback beyond the window (no fallback was needed in this run).

Both reset checks and the wall-height check pass at every append through **99,999,989**, depth **5,761,454**. The hot head peaks at **174** cells; no reset certificate reads beyond cell **175**. This does not assert a uniform bound.

```js
const result = (()=>{
function audit(N) {
 const C=new Uint8Array(1+(N>>>1));const G=new Uint32Array(1+(N>>>5)),F=new Uint32Array(8);
 const A=new Int32Array(4096),B=new Int32Array(4096);let H=A,J=B;
 for(let p=3;p*p<=N;p+=2)if(!C[p>>>1])for(let q=p*p;q<=N;q+=2*p)C[q>>>1]=1;
 let p=3,d=1,t=0,peak=0,cmax=0,probes=0,terms=0,hotsteps=0;
 function bit(j){
   probes++;if(j<256)return (F[j>>>5]>>>(j&31))&1;let x=0;
   for(let s=j;;s=(s-1)&j){{const k=d-1-j+s;x^=(G[k>>>5]>>>(k&31))&1;};terms++;if(!s)break;}
   return x;
 }
 for(let q=5;q<=N;q+=2)if(!C[q>>>1]){
   const gap=(q-p)/2;
   let s=0,need=gap-1;
   for(let j=0;j<t;j++){if(H[j]>1)need=Math.max(need,s+2*H[j]-1);s+=H[j];}
   let k=t;while(s<need&&k<d-1)s+=bit(k++);
   if(s<need)throw Error(["reset",d,q,need,s]);
   cmax=Math.max(cmax,k);
   let v=gap,j=0,nt=0;
   while(j<d-1&&(j<t||v>1)){
     if(j>=H.length)throw Error(["hot capacity",d,j]);
     J[j]=v;if(v>1)nt=j+1;
     v=Math.abs(v-(j<t?H[j]:bit(j)));j++;
   }
   if(j===d-1&&v>1)throw Error(["height",d,q,v]);
   hotsteps+=j;peak=Math.max(peak,nt);
   G[d>>>5]|=(gap&1)<<(d&31);
   let a=gap&1;for(let k=0;k<8;k++){let z=F[k];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;F[k]=(z<<1)^(-a);a^=z>>>31;}d++;p=q;t=nt;[H,J]=[J,H];
 }
 return {p,d,peak,cmax,probes,terms,hotsteps};
}
return audit(100000000);
})();
if(result.p!==99999989||result.d!==5761454||result.peak!==174||result.cmax!==175||result.terms!==0) throw Error(JSON.stringify(result));
console.log(result);
```
