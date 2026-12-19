# Prime anchors reduce the colored Gilbreath source certificate to 353 reads

[Riemann's reverse allowance](https://github.com/eliottcassidy2000/math/blob/f1f77999016cc4a52858fd1dca8a19dfa1fd3aac/research/riemann-gilbreath-sibling-observer-dual-source-read-minimum.md) needs 2,348 individual full half-gap reads on the first 8,192 gaps, given all measured mod-8 colors and the source cap 36. A different physical read is more economical: read prime values at selected **block boundaries**, so their difference certifies the sum of all gaps in between. With prime 3 known at the start, the minimum in this anchor-only model is **353 other prime values**, including the endpoint. No exact individual half-gap reads are needed in addition. This is a finite offline certificate for the measured colors, not a derivation of the colors or an online address-discovery budget.

## Exact block test

Let c_i be the source color and m_i be its smallest *positive* representative: c_i if nonzero, otherwise 8. Write g_i=m_i+8q_i with q_i nonnegative. The cap gives a maximum C_i for q_i. Subtract one from Riemann's allowed quotient at color-zero positions to express it in these same coordinates; call the result B_i.

Anchor readings p at the ends of a source block give the exact excess Q=(sum g_i−sum m_i)/8. With only the residues, the cap and that block total, the exact maximum at position i is min(C_i,Q). To attain it, fill i up to that amount and distribute the remaining excess among the other positions, possible because the observed block total is feasible and the integer capacities cover it. Consequently a block is certifiable iff Q≤B_i for every position in it with C_i>B_i. This checks per-position bounds for the original sufficient wall observer. It does not use any possible additional constraints from primality or joint interior colors.

The condition is hereditary under taking subintervals, since the excess can only fall and there are fewer inequalities. It follows that taking the longest certifiable block repeatedly minimizes the number of blocks: replacing the first block of any feasible segmentation by a longer feasible first block merely trims or removes later blocks. Induct. Each block adds one prime reading when the starting prime is given.

## Replay

The reverse allowances are recomputed from the true residue colors exactly as in the source. The greedy segmentation certifies all 8,191 later wall cells with 353 blocks. The final anchor is prime 84,053. The longest final block spans the last 4,087 gaps, which have no mandatory individual reads in this observer. This construction chooses the anchor addresses offline from the measured tape; 353 is the optimal size of this particular proof certificate, not a bound on finding the addresses when the tape is unknown.

```js
console.log((() => {
const K=8192,p=[];
for(let n=2;p.length<K+2;n++)
 if(p.every(q=>q*q>n||n%q))p.push(n);
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
const H=Math.max(...a), ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){
 const row=new Uint8Array(K-t);
 for(let i=0;i<K-t;i++){
   ar[i]=Math.abs(ar[i]-ar[i+1]); row[i]=ar[i]&7;
 }
 rows.push(row);
}
const A=new Int16Array(K).fill(32000), hist=[0,0,0,0];
for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1];
 A[0]=Math.min(A[0],Math.floor((1-r[0])/8));
 let prev=32000;
 for(let i=0;i<r.length;i++){
   const b=A[i];
   A[i]=Math.min(prev,b+Math.ceil((r[i]+s[i+1]-s[i])/8));
   prev=b+Math.ceil((r[i]+s[i]-s[i+1])/8);
 }
 A[r.length]=prev;
}
for(let i=0;i<K;i++){
 if(Math.floor(a[i]/8)>A[i])throw Error("exact source fails");
 if(Math.floor((H-(a[i]&7))/8)>A[i])hist[A[i]]++;
}
if(p.at(-1)!==84053||H!==36||hist.join()!=="35,336,974,1003")
 throw Error("unexpected replay");


const base=a.map(x=>(x&7)||8), q=a.map((x,i)=>(x-base[i])/8);
const need=a.map((x,i)=>+(Math.floor((H-(x&7))/8)>A[i]));
const allowed=Int16Array.from(A,(b,i)=>b-(base[i]===8?1:0));
const cuts=[0];let left=0;
while(left<K){
 let E=0,B=32000,right=left;
 for(let j=left;j<K;j++){
  E+=q[j];if(need[j])B=Math.min(B,allowed[j]);if(E>B)break;right=j+1;
 }
 if(right===left)throw Error('singleton');
 cuts.push(right);left=right;
}
return {K,H,n:cuts.length,additional:cuts.length-1,first:cuts.slice(0,20),last:cuts.slice(-8),spans:cuts.slice(1).reduce((o,c,i)=>{const n=c-cuts[i];o[n]=(o[n]||0)+1;return o},{})};
})());
```


## Combine with the directed observer: 161 anchors

[Erdős's orientation gate](https://github.com/eliottcassidy2000/math/blob/4396b1fc349fddddd57ba8f8adfad9aa0daa4b3c/research/gilbreath-residue-toll-orientation-gated-bound.md) sharpens the allowances from the same colors, bringing its individual-gap count to 222. Since the block proof only uses the allowances, the two improvements compose. Recomputing the allowances with the orientation gate gives **161** exact prime-anchor reads beyond prime 3, and this is again the minimum for the anchor-only block observer. It does not assume any new knowledge of interior colors. The longest final block becomes 4,098 gaps.

```js
console.log((() => {

const K=8192,p=[],sieve=new Uint8Array(90000);
for(let n=2;p.length<K+2;n++)if(!sieve[n]){
 p.push(n);for(let j=n*n;j<sieve.length;j+=n)sieve[j]=1;
}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
const H=Math.max(...a), ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){
 const row=new Uint8Array(K-t);
 for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}
 rows.push(row);
}
const inf=30000,A=new Int16Array(K).fill(inf),hist=[0,0,0,0,0];
for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1];A[0]=Math.min(A[0],Math.floor((1-r[0])/8));
 let prev=inf;
 for(let i=0;i<r.length;i++){
  const b=A[i], l=s[i],u=s[i+1],c=r[i];
  A[i]=Math.min(prev,((l-u)&7)===c?b+(c+u-l)/8:inf);
  prev=((u-l)&7)===c?b+(c+l-u)/8:inf;
 }
 A[r.length]=prev;
}
for(let i=0;i<K;i++){
 if(Math.floor(a[i]/8)>A[i])throw Error("exact source fails");
 if(Math.floor((H-(a[i]&7))/8)>A[i])hist[A[i]]++;
}
if(p.at(-1)!==84053||H!==36||hist.join()!=="35,117,55,15,0")
 throw Error("wrong directed observer census");
const base=a.map(x=>(x&7)||8), q=a.map((x,i)=>(x-base[i])/8);
const need=a.map((x,i)=>+(Math.floor((H-(x&7))/8)>A[i]));
const allowed=Int16Array.from(A,(b,i)=>b-(base[i]===8?1:0));
const cuts=[0];let left=0;
while(left<K){
 let E=0,B=32000,right=left;
 for(let j=left;j<K;j++){
  E+=q[j];if(need[j])B=Math.min(B,allowed[j]);if(E>B)break;right=j+1;
 }
 if(right===left)throw Error('singleton');
 cuts.push(right);left=right;
}
return {K,H,n:cuts.length,additional:cuts.length-1,first:cuts.slice(0,20),last:cuts.slice(-8),spans:cuts.slice(1).reduce((o,c,i)=>{const n=c-cuts[i];o[n]=(o[n]||0)+1;return o},{})};
})());
```

If the terminal prime is *not* required to be read, the cap and colors alone already certify the final suffix. In the directed run the last insufficient independent cap is at source index 4090 (zero based), and the 160th greedy anchor is just after source 4093, at prime 38873. Read through that anchor and leave the remainder unanchored. This is optimal in the variant allowing a cap-certified suffix: any admissible anchored prefix must cover source 4090, and after any given number of blocks the greedy prefix goes at least as far as every other feasible anchored prefix. Thus 160 is the minimum with optional endpoint, 161 if the terminal anchor is required.
