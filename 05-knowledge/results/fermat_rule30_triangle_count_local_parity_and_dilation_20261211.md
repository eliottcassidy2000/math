# What one triangle-tower Hamilton count sees locally, and a spatial one-count decoder

This uses the [ordinal triangle construction and normalized count formula](https://github.com/eliottcassidy2000/math/commit/5511d74be98fd3d1cea7c705abcde4576e6e5cb4), not the lean width-plus-two tournament. For a word \(b_1,\ldots,b_k\), put \(B=\sum_i b_i4^{k-i}\), \(A_\ell=\sum_i b_i b_{i+\ell}\) for \(1\le\ell<k\), and \(Q=\sum_{\ell\ge1}4^{\ell-1}A_\ell\). Then
\[
 N(b)=H(T(b))/3^{k-2}=9+9B-3b_k-A_1-9Q.
\]

## Unpadded mod 4 counts transport row parity exactly

Reduction modulo 4 gives \(N(b)\equiv1+6b_k-2A_1\bmod4\); reduction modulo 9 gives \(N(b)\equiv-3b_k-A_1\bmod9\). Thus if the last bit is known, \(N\bmod36\) determines \(A_1\bmod18\), and \(N\bmod4\) alone determines its parity.

For single-seed Rule 30 the last bit is always 1. On a row, including zeros outside its support, the local rule over \(\mathbb F_2\) is \(a+b+c+bc\). Summing over all sites yields \(w_{t+1}=w_t+A_1(t)\bmod2\), where \(w_t\) is the Hamming weight at time \(t\). Consequently the normalized ordinary Hamilton count of row \(t\) is 1 mod 4 precisely when the parity flips from row \(t\) to row \(t+1\), and 3 precisely when it stays. This recovers the whole global parity trace from the mod 4 row-count stream and the known seed. The same mechanism works for any zero-preserving nearest-neighbor rule whose Boolean polynomial has only linear terms and an adjacent-pair term (or both adjacent-pair terms): their spatial sum uses only \(w_t\) and \(A_1(t)\). No center-column statistic follows.

## Exactly when the count misses one changed bit

For the flip \(b_i=0\to1\) at an interior or first position \(i<k\), set \(r=k-i\) and write \(P,V\) for the base-four integers of the old prefix and the **reversed** suffix around \(i\). Then
\[
 \Delta N=9(4^r-P-V)-b_{i-1}-b_{i+1}
\]
with the absent left neighbor read as 0. Equality forces both adjacent bits to be zero and \(P=4^r-V\). If \(V>0\), its lowest nonzero base-four digit is 1; at that position the difference \(4^r-V\) has digit 3. It cannot be the prefix. Thus \(V=0\), \(P=4^r\), and necessarily \(i\ge r+2\). Conversely that one-hot prefix and zero suffix give equality. Flipping the last bit changes the count by \(6-b_{k-1}-9P\), never zero. In particular, the count on any fixed-length family ending in 1 distinguishes every pair of words at Hamming distance one. Appending **any** guard with a 1 has the same property for the payload, though it need not distinguish pairs at larger Hamming distance.

## A spacing encoder also returns every lag correlation

Insert \(d-1\) zero triangles *between* successive payload triangles, \(d\ge2\), and set \(q=4^d\). If a known upper bound for the payload weight is \(w\ge1\), take \(q\ge w+4\). If sparsity is unknown one may take \(w=k\). Let \(N_d\) be the normalized single count of the spaced word. The spaced adjacency is zero, so \(b_k\) is known from \(N_d\bmod9\); the following integer then has base-\(q\) digits in the interval \([1-w,4]\):
\[
 F=\frac{4}{9}\big(N_d-9+3b_k\big)
   =4b_k+\sum_{\ell=1}^{k-1} q^\ell(4b_{k-\ell}-A_\ell).
\]
Indeed each positive-lag pair chain among the ones is acyclic, so \(A_\ell\le w-1\). The interval is shorter than a residue period, and repeated division with the representative in this interval gives the unique signed digits. This is ordinary radix recovery with negative digits, not an assumption about positive carries.

The highest nonzero digit is at lag \(k-j_0\) when \(j_0\) is the first 1: the digit there equals \(4-b_k\), and at bigger lags both terms vanish. An all-zero recording comes only from the zero payload. Strip the recovered leading zeros, giving length \(k'\). Having recovered \(j-1\) sites from each end, examine the digit at lag \(k'-j\). All interior contributions to its pair sum are already known, so subtracting them from that pair sum (equivalently, adding them back to the signed digit) leaves
\[
 (4-b_{k'}) b_j - b_{k'-j+1}.
\]
The four possibilities are distinct. If the two positions coincide at the center, the expression reduces to \((3-b_{k'})b_j\), again distinguishing the bit. Induction recovers both the full word and every \(A_\ell\). The construction uses \(3(d(k-1)+1)+1\) vertices. For arbitrary payloads this is larger than the best appended guards, but for weight at most 12 it uses only one inserted zero per gap; it provides a direct correlation readout in addition to the word.

The replay checks 4,094 exact decodes including leading zeros, 20,481 individual flips, and the parity transport on the first 64 Rule 30 steps.

~~~js
function N(w){
 const k=w.length;
 let B=0n,Q=0n,A=0n;
 for(let i=0;i<k;i++){
   B=4n*B+BigInt(w[i]);if(i&&w[i-1]&&w[i])A++;
   if(w[i])for(let j=i+1;j<k;j++)if(w[j])Q+=4n**BigInt(j-i-1);
 }
 return 9n+9n*B-3n*BigInt(w[k-1])-A-9n*Q;
}
const mod=(x,b)=>(x%b+b)%b;
function decode(n,k,w,d){
 const q=4n**BigInt(d),end=n%9n===6n?1:0;
 let f=4n*((n-9n+3n*BigInt(end))/9n);
 const C=[];
 for(let i=0;i<k;i++){
   const z= mod(f+BigInt(w-1),q)-BigInt(w-1);
   if(z>4n||z<1n-BigInt(w))throw Error("digit");
   C.push(Number(z)); f=(f-z)/q;}
 if(f)throw Error("overflow");
 let n0=C.findLastIndex(x=>x!==0)+1;if(!n0)return Array(k).fill(0);
 const b=Array(n0);b[0]=1;b[n0-1]=end;
 for(let j=1;j<n0-1-j;j++){
   const base=4-end, l=n0-1-j;
   let u=C[l];for(let i=1;i<j;i++)u+=b[i]*b[i+l];
   b[j]=+(u>0);b[l]=base*b[j]-u;
 }
 if(n0%2===1&&n0>1){
   const j=(n0-1)/2;let u=C[j];
   for(let i=1;i<j;i++)u+=b[i]*b[i+j];
   b[j]=u/(3-end);
 }
 return [...Array(k-n0).fill(0),...b];
}
let decoded=0,flips=0,collisions=0;
for(let k=1;k<=11;k++)for(let a=0;a<(1<<k);a++){
 const b=Array.from({length:k},(_,i)=>a>>(k-1-i)&1),w=Math.max(1,b.reduce((s,x)=>s+x,0));
 let d=2;while(4**d<w+4)d++;
 const spaced=b.flatMap((x,i)=>i<k-1?[x,...Array(d-1).fill(0)]:[x]);
 if(String(decode(N(spaced),k,w,d))!==String(b))throw Error("decode");
 decoded++;
 const m=N(b);
 for(let i=0;i<k;i++)if(!b[i]){
   const c=b.slice();c[i]=1;const r=k-i-1;
   const pred=r>=1 && i>r && b.every((v,j)=>v===+(j===i-r-1));
   if((m===N(c))!==pred)throw Error("flip");
   if(pred)collisions++;flips++;
 }
}
let b=[1],rows=0;
for(let t=0;t<64;t++){
 const padded=[0,0,...b,0,0],c=Array.from({length:b.length+2},(_,j)=>padded[j]^(padded[j+1]|padded[j+2]));
 const A=Number(mod(1n+6n*BigInt(b.at(-1))-N(b),4n)/2n);
 if((b.reduce((s,x)=>s^x,0)^A)!==c.reduce((s,x)=>s^x,0))throw Error("parity");
 b=c;rows++;
}
text({decoded,flips,collisions,rows});
~~~
