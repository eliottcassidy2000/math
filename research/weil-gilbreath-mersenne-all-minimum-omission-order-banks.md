# All minimum omission-order banks on Mersenne widths

Let N=2^r−1, r>=3, with N+1 points and both endpoints retained. [Hadamard's theorem](https://github.com/eliottcassidy2000/math/blob/8aad521c73d41dcfa7c3edf2b8d8f4dbe4b1e2ee/research/hadamard-gilbreath-mersenne-omission-order-optimum.md) gives a lower bound of r−1 distinct orders and forces a choice from each band [Q−1,2Q−2], Q=2,4,...,2^(r−1), with the final band extended to N−1. Here are **all** minimum banks, allowing every coefficient at each chosen order:
- For each nonfinal power Q choose **any** order in [Q,2Q−2], not Q−1.
- For the final power Q0=2^(r−1), choose **any** order in [Q0−1,N−1].

Thus there are exactly `2^(r−1) * product_{j=1}^{r−2}(2^j−1)` minimum banks. At N=7,15,31,63 these counts are 4,24,336,10080. The adjacent-swap reports alone suffice except when the final order m leaves N−m a power of two. In those r choices of final order exactly one additional base report is necessary.

## Unbroken and broken path strips

Use the [exact fixed-order path basis](https://github.com/eliottcassidy2000/math/blob/7388a9ae3c01f0b00f861115708ae0b982a49a0c/research/heraclitus-gilbreath-fixed-order-omission-coefficient-rank-path.md). For m<Q0 let Q be the highest power of two in m (so Q<=m<2Q). At each noncentral left index i<Q0−1, the edge is enabled exactly when
`i>=ceil(m/2) and i is not −1 modulo 2Q.`
For i<m the interval permits submask zero exactly when i>=ceil(m/2). For i>=m it asks for a submask of N−m in [i−m+1,i]. Since N is Mersenne, those submasks are the numbers in [0,N] with zero bits wherever m has ones. In each block of size 2Q the low submask residues range from 0 to T=2Q−1−m<Q. Internal consecutive gaps have length <=Q<=m; the gap from the last residue T to the next block start has length m+1. Exactly the last site of that gap (residue −1) misses the window. The central edge also misses this window for every m<Q0; the extra lower bound at the central site can only remove an edge. Reflect for the right. In particular every noncentral chosen m in [Q,2Q−2] supplies all edges from Q−1 to 2Q−2 on the left. The consecutive bands, then their reflections, supply all but the central edge.

Why reject Q−1 in a nonfinal band? Consider the left and right cut indices Q−1 and N−Q. By Hadamard's band proof, every coefficient at any order outside this band has even support on both corresponding sides. At m=Q−1 neither crossing edge is enabled, and the only remaining base vector contributes at most one dimension to the pair of cut values. Full relative interior parity has two independent coordinates at these distinct cuts. So selecting Q−1 within that band cannot work, even if all selected reads are used.

## The last independent mark

The final m=Q0−1 has S=N−m=Q0, and its base vector crosses the central cut (the dyadic case of the [closed fixed-order rank formula](https://github.com/eliottcassidy2000/math/blob/f5c75235f55828ab017247e6130168a46b745a14/research/weil-gilbreath-omission-rank-closed-heavy-and-dyadic.md)). If m>=Q0, the same interval theorem gives one connected interval of enabled edges containing the center whenever S>1 is not a power of two. If S is a power of two, the single missing middle edge is repaired by one base: its marks lie on opposite sides, including S=1 where the two adjacent base marks are the entire report. This proves sufficiency and the exact count of banks requiring a base.

The independent band choices give a structural factorization, analogous to the [absolute guard bank registers](https://github.com/eliottcassidy2000/math/blob/59a62c4f77433459ef96d841026915dfbf745dc0/research/gilbreath-eight-gap-30-physical-composite-marks-1120-optimal-banks.md). Unlike the guards, these are linear relative parity reads; neither classification determines an integer overflow.

```js
const test=R=>{
 const N=2**R-1,P=[];
 for(let m=1;m<N;m++){
  let v=0n,e=0n; const S=N-m;
  for(let i=1;i<N-1;i++){const l=Math.max(0,i-m+1,2*i+2-N),h=Math.min(S,i,2*i-m);let best=0;
   for(let j=1<<Math.floor(Math.log2(S));j>=1;j>>=1)if((S&j)&&best+j<=h)best+=j;
   if(l<=h&&best>=l)e|=1n<<BigInt(i-1);
  }
  let s=0;for(let i=1;i<=N-1;i++){const a=i-Math.max(0,m-i),b=N-i-Math.max(0,Math.min(m,i-1));if(a>=0&&b>=0&&!(a&b))s^=1;if(i<N-1&&s)v|=1n<<BigInt(i-1);}if(s)throw Error('unbalanced base');
  P[m]=[v,e];
 }
 const B=[];for(let r=1;r<R;r++){const Q=2**r;B.push(Array.from({length:(r===R-1?N-1:2*Q-2)-(Q-1)+1},(_,i)=>Q-1+i));}
 const ALL=(1n<<BigInt(N-2))-1n, A=[],hist={},sets=B.map(()=>new Set()),sel=[];
 let seen=0;
 function visit(i,e){
  if(i===B.length){
   seen++;const holes=ALL^e;let h=0,H=holes;while(H){H&=H-1n;h++;}if(h>B.length)return;
   const T=new Map();let r=0;
   for(const m of sel){let v=P[m][0]&holes;while(v){const q=v&-v;if(T.has(q))v^=T.get(q);else{T.set(q,v);r++;break;}}}
   if(r!==h)return;
   A.push(sel.slice());hist[h]=(hist[h]??0)+1;
   for(let i=0;i<B.length;i++)sets[i].add(sel[i]);
   return;
  }
  for(const m of B[i]){sel.push(m);visit(i+1,e|P[m][1]);sel.pop();}
 }
 visit(0,0n);return {R,N,seen,count:A.length,hist,used:sets.map(a=>[...a]),examples:A.slice(0,12),all:A.length<200?A:undefined};
};
for(let r=3;r<=6;r++){
 const x=test(r),M=2**(r-1),P=Array.from({length:r-2},(_,i)=>2**(i+1)-1).reduce((a,b)=>a*b,1);
 if(x.count!==M*P||x.hist[1]!==r*P||x.hist[0]!==((M-r)*P)||Object.keys(x.hist).length!==2)throw Error(JSON.stringify(x));
 console.log(r,x.count,x.hist);
}
```
