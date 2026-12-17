# Exact two-append test on a restricted first-gap band

Let a be an old hole-free half-gap right edge, of length n and maximum driver K. For **any specified interval [L,U] of positive first half-gaps below the old ceiling**, one can decide in **O(n(K+1))** arithmetic operations whether some first gap in that interval makes the new edge have a hole. We can test the full new interval or only its positive part, and return a concrete first-gap witness. Binary search then finds the first bad gap in O(n(K+1) log(2+Σa)) operations, without assuming that bad gaps themselves form an interval.

This joins the [height-capped exact test for the entire ceiling](https://github.com/eliottcassidy2000/math/blob/26ab7e52dbdbbfc57c71e5d7be5cf5c3f4f81e5d/research/gilbreath-leading-two-append-exact-height-capped-dynamic-test.md) to the [unbounded suffix orbit hull](https://github.com/eliottcassidy2000/math/blob/f8b297204e740fe1206f2924d1aad9212c673250/research/gilbreath-exact-all-suffix-orbit-mass-monotone-hull.md). Simply minimizing over a free suffix loses the prescribed gap restriction. On the synthetic old edge (4,2,1), the bad first gaps for positive second-gap renewal are exactly {1,5,6,7}; the interior band [2,4] is genuinely safe. At the real prime prefix through 29, first half-gap 4 causes a zero-only hole, but no allowed positive first gap causes a positive second-gap hole. This is a two-step decision result, not a prime-gap bound or a proof of indefinite renewal.

## The exact restricted test

Write S_i for the old prefix sum up to but not including i and B_i=Σ_(k<i)(k+1)a_k. A first gap x gives new drivers y_0=x and y_(i+1)=|y_i−a_i|. A new gate i is bad when y_i>c_i+Σ_(j>i)y_j; here c_i=1 for the full interval. For the positive-only criterion c_0=2 and all other c_i=1, by the [positive gap-band theorem](https://github.com/eliottcassidy2000/math/blob/8b5faf4858562d20ad35703db96c6c1e394f89f1/research/gilbreath-positive-gap-band-single-prime-deletion.md).

- **Prefix reachability:** propagate the even and odd sets separately. A stride-two integer interval maps under a fold to another exact stride-two interval. Its maximum is the larger endpoint image. Its minimum is the nearer endpoint image if the center is outside the interval, otherwise 0 or 1 according to parity. Thus each gate's reachable values are known without enumerating any first gaps.
- **Low branch:** set j=i+2. If y_j≤K, then y_i≤K+a_i+a_(i+1)≤3K. Indeed if either intermediate value is already in [0,K] it stays there, and any step above K is subtraction. Scan just the intersection of the reachable intervals with this bound, using the ordinary backward cost C_j(v)=Σ_(k≥j)y_k evaluated at y_j. Only one finite DP row is needed at a time.
- **High branch:** if y_j>K, every earlier value was above K and every prior fold was subtraction. In particular y_i−y_(i+1)=a_i, so the exact gate uses the minimum of C_j(y_j). For any first entry t>j into the core at value v, the corresponding *original* first gap is the label u=v+S_t. Hence the entry line from the suffix hull is admitted exactly when **L≤u≤U**, regardless of which earlier gate queries it. Its value at j is C_t(v)+tv+B_t−ju−B_j+jS_j. There is no never-entering candidate for K≥1, because hole-freeness of the old edge forces y_n≤1 for every subceiling first gap. For K=0 there are no failures.
- Insert only admitted entry lines, in decreasing t and v order. They have monotone slopes and are queried at decreasing j as in the original hull. Split by original parity, using the transported parity at the gate to address the right hull. Filtering by one global input band never changes the insertion order. The returned line gives the original gap directly; for a low witness, walk backward through the two exact reachable intervals.

The terminal driver cannot exceed 1. The penultimate driver can be tested directly since it is at most 1+a_(n−1). Each gate scans O(K+1) positions and adds O(K) lines; the hull takes amortized constant time per update or query. The working space is O(n(K+1)) in this simple replay (usually much smaller). Taking an OR over [1,b] as b grows is monotone, which is all the binary search needs.

## Replay

```js
function renew(a,minGap=1,maxGap=null,positiveOnly=false) {
 const n=a.length,K=a.reduce((m,x)=>Math.max(m,x),0),S=[0n],B=[0n];
 for(let i=0;i<n;i++){S.push(S[i]+BigInt(a[i]));B.push(B[i]+BigInt((i+1)*a[i]))}
 const total=Number(S[n])+1;
 for(let i=0;i<n;i++)if(a[i]>total-Number(S[i+1]))throw Error("old edge has hole");
 const P=minGap,Q=maxGap??total;if(P<1||Q>total||P>Q)throw Error('input band');
 const interval=Array.from({length:n+1},()=>[]);
 for(let start=0;start<2;start++){
  let p=start,lo=P+((P^p)&1),hi=Q-((Q^p)&1);
  if(lo>hi)continue;
  for(let i=0;i<=n;i++){
   interval[i].push([lo,hi,p]);if(i===n)break;
   let a0=a[i],v1=Math.abs(lo-a0),v2=Math.abs(hi-a0);
   lo=a0<lo?v1:a0>hi?v2:((a0^lo)&1);
   hi=Math.max(v1,v2);
   p^=a0&1;
  }
 }
 const groups=[[],[]],head=[0,0];
 const val=(l,j)=>l.m*BigInt(j)+l.b;
 function put(l,w){
  let L=groups[w],h=head[w];while(L.length-h>=2){const z=L.at(-2),v=L.at(-1);if((z.b-v.b)*(l.m-v.m)>(v.b-l.b)*(v.m-z.m))break;L.pop()}L.push(l);
 }
 function get(j,w){let L=groups[w];if(head[w]===L.length)return null;while(head[w]+1<L.length&&val(L[head[w]+1],j)<=val(L[head[w]],j))head[w]++;return L[head[w]]}
 function reg(t,v,F){let u=BigInt(v)+S[t];if(u<BigInt(P)||u>BigInt(Q))return;put({m:-u,b:F+BigInt(t)*BigInt(v)+B[t],t,v},Number(u&1n));}
 let C=Array.from({length:K+1},(_,i)=>BigInt(i));
 const fail=(i,y)=>({i,y,first:findInput(a,interval,i,y)});
 if(n){let i=n-1,cap=i===0&&positiveOnly?2:1;
  for(let [lo,hi] of interval[i])for(let y=lo;y<=hi;y+=2)if(y>cap+Math.abs(y-a[i]))return fail(i,y);}
 for(let j=n;j>=2;j--){
  const i=j-2,cap=i===0&&positiveOnly?2:1;
  for(let [lo,hi,p] of interval[i]){
   const limit=Math.min(hi,K+a[i]+a[i+1]);
   for(let y=lo;y<=limit;y+=2){
    const x=Math.abs(y-a[i]),z=Math.abs(x-a[i+1]);
    if(BigInt(y-cap-x)>C[z])return fail(i,y);
   }
   const parity=p^Number(S[i]&1n), l=get(j,parity);
   if(l){
    const sum=val(l,j)-B[j]+BigInt(j)*S[j];
    if(BigInt(a[i]-cap)>sum){
      const y=Number(-l.m-S[i]);
      if(y<lo||y>hi||(y&1)!==p)throw Error("high branch outside interval");
      return fail(i,y);
    }
   }
  }
  if(j>2){
   for(let v=K;v>K-a[j-1];v--)reg(j,v,C[v]);
   C=C.map((_,x)=>BigInt(x)+C[Math.abs(x-a[j-1])]);
  }
 }
 return null;
}
function findInput(a,I,i,y){
 for(let j=i-1;j>=0;j--){
  const z1=a[j]+y,z2=a[j]-y;
  const valid=z=>I[j].some(([l,h,p])=>z>=l&&z<=h&&(z&1)===p);
  if(valid(z1))y=z1;else if(valid(z2))y=z2;else throw Error("bad witness");
 }
 return y;
}
const upd=(a,x)=>{const b=[x];for(let y of a)b.push(Math.abs(b.at(-1)-y));return b;}
const failIndex=(a,pos)=>{let s=1;for(let i=a.length-1;i>=0;i--){if(a[i]>s+((i===0&&pos)?1:0))return i;s+=a[i]}return -1};
function verify(){
 let trials=0;
 for(let n=0;n<=7;n++)for(let z=0;z<4**n;z++){
  const a=Array.from({length:n},(_,i)=>(z>>>(2*i))&3);if(failIndex(a,false)>=0)continue;
  for(let p of [false,true]){
   let any=false;for(let x=1;x<=1+a.reduce((s,t)=>s+t,0);x++)if(failIndex(upd(a,x),p)>=0){any=true;break}
   let r=renew(a,1,null,p);
   if(any!==!!r||r&&(r.first<1||r.first>1+a.reduce((s,t)=>s+t,0)||failIndex(upd(a,r.first),p)<0))throw Error(JSON.stringify({a,p,any,r}));trials++;
  }
 }
 return trials;
}
function restricted(){
 let cases=0,seed=123;
 const R=n=>{seed=(Math.imul(seed,1664525)+1013904223)|0;return (seed>>>0)%n};
 for(let n=1;n<=9;n++)for(let it=0;it<500;it++){
  const a=[];let U=1;for(let j=0;j<n;j++){let x=R(U+1);U+=x;a.unshift(x)}
  const lo=1+R(U), hi=lo+R(U-lo+1);
  for(let p of [false,true]){
   let b=[];for(let x=lo;x<=hi;x++)if(failIndex(upd(a,x),p)>=0)b.push(x);
   const r=renew(a,lo,hi,p);
   if(!!b.length!==!!r||(r&&!b.includes(r.first)))throw Error(JSON.stringify({a,lo,hi,p,b,r}));
   cases++;
  }
 }
 return cases;
}
function first(a,positiveOnly=false){
 let U=1+a.reduce((x,y)=>x+y,0), l=1,h=U;if(!renew(a,l,h,positiveOnly))return null;
 while(l<h){const m=Math.floor((l+h)/2);if(renew(a,1,m,positiveOnly))h=m;else l=m+1;}return l;
}
if(verify()!==9740 || restricted()!==9000)throw Error("census");
if(first([4,2,1],true)!==1||renew([4,2,1],2,4,true))throw Error("restricted example");
let a=[];for(const x of [1,1,2,1,2,1,2,3])a=upd(a,x);
if(first(a)!==4||first(a,true)!==null)throw Error("prefix through 29");
```
