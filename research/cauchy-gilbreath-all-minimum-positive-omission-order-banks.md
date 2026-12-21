# All minimum omission-order banks at every width

Let N>=4, use N+1 points with both endpoints retained, and recover relative parity of the N−1 interior points using all coefficient reports at each chosen positive omission order. [The popcount theorem](https://github.com/eliottcassidy2000/math/blob/e4bd5ba47937a6d42a2569bd997e286136b9ce86/research/euler-gilbreath-popcount-order-bank-all-N.md) gives the optimum number of distinct orders. The complete optimum-bank classification is:

* For each set bit Q>=2 of N, put i=N mod Q. Independently choose one order from [i+1,2i].
* If N is even, replace the first band's (empty) interval by {1,2}.
* If N=2^r−1, replace the final band's interval by [i,N−1].

There are no other minimum banks. Thus apart from those two boundary adjustments, the exact number factors as the product of the nonzero residues i. This extends [the Mersenne](https://github.com/eliottcassidy2000/math/blob/facdf28499ea47080ad398e5d6c96f0378fa7cef/research/weil-gilbreath-mersenne-all-minimum-omission-order-banks.md) and [pre-Mersenne](https://github.com/eliottcassidy2000/math/blob/06e3b5f1701e62c9827e64dfa1378fcb181e4223/research/weil-gilbreath-pre-mersenne-all-minimum-order-banks.md) factorizations.

## Necessity

Use the private-cut bands in the all-N popcount proof. Even N already has precisely these allowable bands. For odd N each noncentral band might additionally admit m=i by its cut test. At m=i the adjacent edge i and its reflection are both disabled by the submask interval. The base can supply at most one direction on the two distinct cut coordinates. Every other band vanishes on **both** those coordinates, by the same suffix-cut calculation and its reflection. Full recovery needs both directions, so m=i is not enough. The two cuts coincide only at the final band for odd Mersenne N, where the previously described [i,N−1] is the whole permissible band and is known to work.

## Sufficiency uniformly over the free choices

Write a chosen order as m=i+d, 1<=d<=i, and S=N−m. The low part of S modulo Q is Q−d. Successive submasks of Q−d have gaps at most d: the gap of a carry at bit c is c−((Q−d) mod c), and its excess over one is bounded by the sum d−1 of the missing bits.

The swap at edge j is enabled iff some submask of S is in
```
[max(0,j−m+1,2j+2−N), min(S,j,2j−m)].
```
On the left half away from the odd central edge, 2j+2−N<=0. For every i<=j<=i+Q−1 there, if j−m+1<=0 use submask zero. Otherwise use the smallest submask of Q−d at least j−m+1; the latter is at most Q−d, and the chosen submask is at most j−m+d=j−i. This meets both upper bounds j and 2j−m since j>=i>=d. Thus each band supplies a contiguous strip from i to i+Q−1 on that half. The next band begins at i+Q. The first band of odd N starts at i=1; for even N, either first choice gives the canonical order-1 strip, since [orders 1 and 2 have identical swap masks at even N](https://github.com/eliottcassidy2000/math/blob/06e3b5f1701e62c9827e64dfa1378fcb181e4223/research/weil-gilbreath-pre-mersenne-all-minimum-order-banks.md). Reflect the strips to cover the right half.

At odd non-Mersenne N, only the central swap could still be missing. In the final band Q is the highest bit, S=Q−d, and at j=(N−1)/2 its extra lower bound is 1. The preceding rounding argument applies unchanged if j−m+1>=1. Otherwise the smallest nonzero submask is the lowest set bit of S, which fits the upper endpoint min(j,S−1) unless S is a power of two. In that exceptional case S<=Q/2, m>N/2 and the base restores the central direction: with the first m interior sites designated for the base, its coefficient at z=(N+1)/2 is one, since the transposed Pascal right count N−2z+1 is zero. For z>(N+1)/2 the right count is negative if z<=m; if z>m, the coefficient is zero because z>S. Thus it crosses the remaining cut. For odd Mersenne N, the final-band theorem cited above applies, with every earlier strip already covered independently. This proves sufficiency for all choices.

These are exact information counts about the relative parity register, not about integer overflow.

## Direct rank replay through N=100

The replay examines every combination admitted by the private-cut lower bounds, computes its swap span, then reduces base reports on the missing cuts. A full bank has quotient rank equal to the number of missing cuts.

```js
function info(N,m){
 let S=N-m,A=[],M=0n,B=0n;
 for(let s=S;;s=(s-1)&S){A.push(s);if(!s)break}
 for(let i=1;i<N-1;i++){let l=Math.max(0,i-m+1,2*i+2-N),h=Math.min(S,i,2*i-m);if(A.some(s=>l<=s&&s<=h))M|=1n<<BigInt(i-1);}
 let z=0;for(let i=1;i<N;i++){let L=i-Math.max(0,m-i),R=N-i-Math.min(m,i-1);if(L>=0&&R>=0&&!(L&R))z^=1;if(z&&i<N-1)B|=1n<<BigInt(i-1);}
 return {m,M,B};
}
function rank(X){let A=new Map;for(let n of X)while(n){let k=n&-n;if(A.has(k))n^=A.get(k);else{A.set(k,n);break;}}return A.size}
function pop(x){let n=0;while(x){x&=x-1n;n++}return n}
function analyze(N){
 let bits=[];for(let b=2;b<=N;b*=2)if(b&N)bits.push(b);
 let F=(1n<<BigInt(N-2))-1n,C=bits.map(b=>info(N,N%b+1));
 let P=C.map((x,i)=>x.M&~C.reduce((a,z,j)=>i===j?a:a|z.M,0n)),lists=C.map(()=>[]);
 for(let j=0;j<bits.length;j++){let i=N%bits[j],lo=j===0?1:i+(N%2===0?1:0),hi=j===0&&N%2===0?2:2*i;if((N&1)&&i===(N-1)/2)hi=N-1;
for(let m=lo;m<=hi;m++)lists[j].push(info(N,m));}
 let E=lists.map((l,i)=>l.filter(x=>(x.M&P[i])===P[i]));
 let tot=0,edge=0,priv=0,privFalse=0,extra=0,sample=[],used=lists.map(()=>new Set);
 function rec(i,M,R,A){if(i===lists.length){let z=F^M,win=rank(R.map(x=>x&z))===pop(z),p=A.every((x,j)=>(x.M&P[j])===P[j]);if(win){tot++;A.forEach((x,j)=>used[j].add(x.m));if(!p)extra++;if(sample.length<5)sample.push([A.map(x=>x.m),pop(z)]);}if(!z)edge++;if(p){priv++;if(!win)privFalse++;}return}
 for(let x of lists[i])rec(i+1,M|x.M,R.concat(x.B),A.concat(x));}
 rec(0,0n,[],[]);
 return {N,tot,edge,priv,privFalse,extra,privLists:E.map(l=>l.map(x=>x.m)),used:used.map(x=>[...x]),sample};
}
for(let N=4;N<=100;N++){
 const a=analyze(N),lists=[];
 for(let Q=2;Q<=N;Q*=2)if(Q&N){
   const i=N%Q;
   const l=!i?1:(N===2*Q-1?i:i+1);
   const h=!i?2:(N===2*Q-1?N-1:2*i);
   lists.push(Array.from({length:h-l+1},(_,j)=>l+j));
 }
 if(JSON.stringify(a.used)!==JSON.stringify(lists)||
    a.tot!==lists.reduce((b,x)=>b*x.length,1))throw Error(JSON.stringify(a));
}
```
