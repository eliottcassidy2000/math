# All minimum order banks one before Mersenne

For N=2^r−2, r>=3, [Hadamard's reflected-cut proof](https://github.com/eliottcassidy2000/math/blob/290f381d007d8f0a451ba1344677aec74d08fd3c/research/hadamard-gilbreath-pre-mersenne-order-optimum-reflected-cuts.md) gives r−1 necessary orders and puts one in each dyadic band. Here is the complete list, even allowing all base reports:
- The first band offers 1 or 2.
- At each remaining nonfinal power Q, choose any m from Q−1 through 2Q−4.
- In the final band, Q0=2^(r−1), choose any m from Q0−1 through N−2.

Every listed bank spans using just the adjacent exchange edges; no base report is necessary. Their number is
`2 * product_{j=2}^{r-1}(2^j−2) = 2^(r−1) * product_{j=1}^{r-2}(2^j−1)`,
exactly the same count as at the [neighboring Mersenne width](https://github.com/eliottcassidy2000/math/blob/facdf28499ea47080ad398e5d6c96f0378fa7cef/research/weil-gilbreath-mersenne-all-minimum-omission-order-banks.md), but with different factor sizes and a different role for base reports.

## Consecutive order pairing at every even N

Write N=2H. The orders 2a−1 and 2a have identical *enabled edge sets* whenever both orders are allowed (their base spaces can differ). In the [path interval test](https://github.com/eliottcassidy2000/math/blob/7388a9ae3c01f0b00f861115708ae0b982a49a0c/research/heraclitus-gilbreath-fixed-order-omission-coefficient-rank-path.md), let 2t range over submasks of 2(H−a). For even order 2a its interval is
`[L,U]=[max(2t,t+a,1), min(2t+2a−1,t+H−1,N−2)]`.
For odd order 2a−1 the submasks are 2t or 2t+1. The first keeps the same L and replaces the upper term 2t+2a−1 by one less. The second keeps U and replaces the lower term 2t by one more. The union is the whole even interval: if both shrink strictly, the only potentially missing overlap is the singleton L=U=2t=2t+2a−1, impossible. All intervals empty in the even case are also empty in the odd case. This pairs edge sets, not arbitrary coefficient spaces.

## Pre-Mersenne strips

On the left half i<=H−1, the even interval test simplifies: i>=a is required, and whenever i>=2a−1 we ask for a submask t of H−a in `[floor(i/2)−a+1, floor(i/2)]`. At i<2a−1 the submask zero suffices exactly when i>=a. Now H=Q0−1 is Mersenne. For q the highest power of two in a, the sliding window misses exactly when floor(i/2) is −1 modulo 2q (use the complement-of-a submask window proof in the Mersenne case). Therefore the left strip is
`i>=a, i not congruent to −2 or −1 modulo 4q`.

For a nonfinal Q>=4 and m in [Q−1,2Q−2], a=ceil(m/2) is in [Q/2,Q−1]. If a<=Q−2 the strip covers [Q−2,2Q−3]. If a=Q−1 it misses i=Q−2. All earlier bands miss that same i by the congruence (their 4q divides Q), and all later bands have a>i. The miss is fatal even with base reads by the nondegenerate reflected-cut test. In the first band both orders supply i=1.

The last band has a>=Q0/2. For every legal m<=N−2, a<=H−1, and the left strip covers the final left index H−1; the earlier strips cover through H−2. Reflection yields every remaining edge. If m=N−1, then S=1 and m is odd, so its entire order space is zero by the [closed rank formula](https://github.com/eliottcassidy2000/math/blob/f5c75235f55828ab017247e6130168a46b745a14/research/weil-gilbreath-omission-rank-closed-heavy-and-dyadic.md). It cannot supply the compulsory final band.

The order pairing is a marked diagonal overlap, comparable to the [tournament simplex–cuboid split](https://github.com/eliottcassidy2000/math/blob/4e696c02fc2433095ae27afd9e245d004376d7f5/07-reflections/simplex-cuboid-duality.md), but only the edge coordinate set is identified. The exact all-N order-count law is not implied.

```js
const test=R=>{
 const N=2**R-2,P=[];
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
 const x=test(r),want=2**(r-1)*Array.from({length:r-2},(_,i)=>2**(i+1)-1).reduce((a,b)=>a*b,1);
 if(x.count!==want||x.hist[0]!==want)throw Error(JSON.stringify(x));
 console.log(r,x.count,x.hist);
}
```
