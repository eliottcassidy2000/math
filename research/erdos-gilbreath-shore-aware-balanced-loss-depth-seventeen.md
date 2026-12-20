# Shore-aware two-sided loss certificates through depth 17

Let a real absolute-difference cone have depth n, base values in [0,M], apex A and deficit δ=M−A. Write d_L,d_R for the distances of the base endpoints from {0,M}. At depth 16,
[
min(d_L,d_R) le (66276/359),delta .
]
At depth 17, min(d_L,d_R) ≤ (1239/5)δ = 247.8δ. The fixed-threshold depth-16 factor is about 184.61, versus about 210.19 in the [single-selector depth-16 certificate](https://github.com/eliottcassidy2000/math/blob/fe25794ce9a025e560b63d37f6617928963576ca/research/hardy-gilbreath-two-sided-loss-depth-fifteen.md). A [word-adaptive depth-16 certificate](https://github.com/eliottcassidy2000/math/blob/5923817e0dffa06f41fd598568a8625405ecd778/research/lagrange-gilbreath-depth-sixteen-mixed-certification.md) is stronger there, at about 180.96. These are synthetic real-cone bounds, not an assertion of sharpness or a result about consecutive primes.

The [two-sided loss ledger](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md) uses normalized sibling losses and the last marked deficit as a common simplex. Take the [finite selector bank](https://github.com/eliottcassidy2000/abstract-structures/blob/2ecdbf2a85289de7a62a0dbd55fb142249c0f5cc/abstract-concepts/gilbreath-balanced-finite-ledger-bank-depth15.md), but make its cap fallback depend on the *selected shore*. At row depth k and marked position m, an unmarked site i has coefficient at most the central binomial on i−1 labels when i>m and on k−i−1 labels when i<m. At i=m use 1. These are the named-shore versions of the [position-specific Sperner bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md).

Use T=300 at depth 16 and T=470 at depth 17. If δ≥M/T then the factor T/2 suffices. Under δ<M/T, a bit-zero child with opposite-side parents would have the three deviations sum to M. Any joint bound at most Tδ rules this out. Independently choose a constant shore bound or a ledger bound at each of the three sites, sum first, and then maximize over the common simplex. Every candidate sum is valid; a coordinatewise minimum of two coefficient vectors need not be. Use different valid lower selectors for the left and the right endpoints if useful, without changing the shared loss vector. Each pair's maximum possible smaller read is bounded by the convex hull of its paired coefficients; its candidates are a column or a crossing with the diagonal between two columns. Only two reflected-half turn words need full bank refinement at this threshold. A maximizing word for the certificate is 0000011111111110; its top coefficient pair crosses at loss indices 4 and 10. At depth 17 the bank refines six words; the maximizing certificate word is 00000111111111110 and its crossing also uses loss indices 4 and 10. Neither word is a witness cone.

For fixed M>0 it suffices to check base inputs with no cone entry equal to M/2: the exceptional sets lie in a finite union of hyperplanes, since the cone entries are homogeneous piecewise linear in the independent base entries. The uniform inequality extends to the ties and to δ=0 by continuity. This also justifies assigning one unambiguous half-bit throughout the replay.

## A further exact optimization for this certificate

For fixed T, path and finite bank of valid endpoint upper vectors B (with both shores represented), one need not pick just one left and one right. The envelope bound is exactly the linear program maximizing z subject to z≤b·λ for every b∈B, λ≥0 and Σλ=1. Its dual is the minimum, over probability weights on the vectors in B, of the largest coordinate of their average. The same λ is used for all reads. This gives a certified route to combining several selectors without treating per-coordinate winners as a new valid bound. The numeric claims above do not require solving that larger program.

## Replay (JavaScript)

```js

function run(n,T){
 const Z=Array(n+1).fill(0), cap=(n,i)=>{let N=Math.max(i,n-i)-1,a=1;if(N<0)return a;for(let j=1;j<=(N>>1);j++)a=a*(N+1-j)/j;return a};
 function same(x,y,z,cx,cy,cz){const a=[x,y,z],c=[cx,cy,cz];for(let mask=1;mask<7;mask++){let m=-Infinity;for(let i=0;i<=n;i++){let v=0;for(let j=0;j<3;j++)v+=(mask>>j&1)?c[j]:a[j][i];if(v>m)m=v;}if(m<=T)return true;}return false;}
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]), mx=a=>Math.max(...a);
 const eq=Array.from({length:n},(_,k)=>Z.map((_,r)=>+(k===r))),tail=Array.from({length:n},(_,k)=>Z.map((_,r)=>+(k<r)));
 const shore=(k,i,p)=>i===p?1:cap(i>p?i:k-i,0); function pairs(w,pick){
 let U=[Z],L=[Z],bits=[1],p=0;
 for(let k=0;k<n;k++){
 let step=(w>>k)&1,m=p+step,s=p+1-step,u=[],l=[],bt=Array(k+2).fill(-1);
 u[m]=l[m]=tail[k];u[s]=l[s]=eq[k];bt[m]=1;bt[s]=0;
 function one(i,j,h){
 if(bits[h]===1){u[i]=sub(U[h],l[j]);l[i]=pick(Z,sub(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j];}
 else {u[i]=add(u[j],U[h]);l[i]=pick(Z,sub(l[j],U[h]),sub(L[h],u[j]));if(bits[h]===0&&bt[j]>=0&&(mx(add(add(u[i],u[j]),U[h]))<=T||Math.min(mx(u[i]),shore(k+1,i,m))+Math.min(mx(u[j]),shore(k+1,j,m))+Math.min(mx(U[h]),shore(k,h,p))<=T || same(u[i],u[j],U[h],shore(k+1,i,m),shore(k+1,j,m),shore(k,h,p))))bt[i]=bt[j];}
 }
 for(let i=p-1;i>=0;i--)one(i,i+1,i);
 for(let i=p+2;i<k+2;i++)one(i,i-1,i-1);
 U=u;L=l;bits=bt;p=m;
 }return [U[0],U[n]];
 }
 const pickS=score=>(...ls)=>{let b=ls[0],v=score(b);for(let j=1;j<ls.length;j++){let s=score(ls[j]);if(s>v){b=ls[j];v=s;}}return b};
 const base=pickS(a=>a.reduce((v,x)=>v+x*Math.abs(x),0));
 const opts=[pickS(a=>a.reduce((s,x)=>s+x,0)),pickS(a=>mx(a)),pickS(a=>-mx(a.map(x=>-x))), ...Array.from({length:n+1},(_,i)=>pickS(a=>a[i]))];
 function hub(a,b){
 let P=0,Q=1, pair=[0,0];
 for(let i=0;i<=n;i++){let p=Math.min(a[i],b[i]);if(p*Q>P){P=p;Q=1;pair=[i,i]}}
 for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let ci=a[i]-b[i],cj=a[j]-b[j];if(ci*cj>=0)continue;let p=a[i]*(-cj)+a[j]*ci,q=ci-cj;if(q<0){p=-p;q=-q}if(p*Q>P*q){P=p;Q=q;pair=[i,j]}}
 return {P,Q,pair,v:P/Q};
 }
 let W=[];for(let w=0;w<1<<n;w+=2){let [a,b]=pairs(w,base),H=hub(a,b);W.push({w,a,b,H})}
 W.sort((a,b)=>b.H.P*a.H.Q-a.H.P*b.H.Q); const first=W[0].H;let ans={v:T/2,P:T,Q:2},witness,processed=0;
 for(let {w,a,b,H} of W){if(H.P*ans.Q<=ans.P*H.Q)break;processed++;let L=[a],R=[b];
 for(let f of opts){let [l,r]=pairs(w,f);L.push(l);R.push(r);}
 let h=H;for(let a of L)for(let b of R){let g=hub(a,b);if(g.P*h.Q<h.P*g.Q)h=g;}
 if(h.P*ans.Q>ans.P*h.Q){ans=h;witness=w.toString(2).padStart(n,"0").split("").reverse().join("");}
 }
 return {n,T,first,ans,witness,processed};
}
for (const [n,T,P,Q] of [[16,300,66276,359],[17,470,1239,5]]) {
  const {ans} = run(n,T);
  if (ans.P*Q !== P*ans.Q) throw Error(JSON.stringify(ans));
}
```
