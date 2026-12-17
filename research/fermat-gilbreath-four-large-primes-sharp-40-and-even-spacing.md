# Four large extra sieve primes: sharp Gilbreath lock at fold 40 on the 7# wheel

Start with the sieve primes 2,3,5,7 and add **any four distinct primes greater than 99**. Retain the sieve primes themselves in the increasing sequence. The leading one survives forever, and the first entire row with tail in **{0,2}** is **fold 40**, counting the first gap row as fold zero. This extends the [three-prime sharp depth 36](https://github.com/eliottcassidy2000/math/commit/23b8b196820470784e644995fbe814612c1c6863) in the [finite-sieve model](https://arxiv.org/html/2607.04166v3#S2); it is not a bound on actual primes.

## Four deletions in the periodic tail

A depth-36 cell uses 37 new gaps. Index four deleted old survivor sites as \(i+1+s\), with \(s\) running through \(0=s_0<s_1<s_2<s_3\), and first merge gap \(i\). The first and last modified gap positions in the new indexing are \(s_3-3\) apart, including zero when all four deletes are adjacent. If \(s_3>39\), no depth-36 cell sees all four removals. Each such cell then coincides with one in a configuration with at most three removals and is already binary. Binary here means 0 or 2; it is absorbing under the absolute-difference operation.

There are \(48\binom{39}{3}=438672\) remaining phase and deletion patterns. In the exact replay start at the finite merged block. At fold \(t\) its two untouched neighbors are the old periodic row at slots \(i-t-1\) and \(i+s_3+2\). Four patterns reach the maximum time 40: start 26 with offsets \((0,1,2,9)\) or \((0,1,2,10)\), start 10 with \((0,7,8,9)\), and start 9 with \((0,8,9,10)\). Slots start at zero in the periodic gap row beginning at the old residue 1.

## Why the prime threshold can be halved

In the odd periodic tail, any two old sites divisible by one odd prime \(q\) are at least \(2q\) apart, not merely \(q\). For a depth-40 cell start with its first surviving site and the next 45 old gaps. Each of the four primes can delete at most one of the 45 later sites: those sites span only 44 gaps, whose exact maximal diameter is 198. The window therefore contains at least the 42 survivors needed to form the 41 gaps of the depth-40 cell. This proves that no unmodeled deletion can enter a tail audit for \(q>99\).

The leading prefix stays unchanged through the needed folds: the first old-wheel site deleted by \(q\) is \(11q\), as \(q\) itself is retained and 11 is the first old survivor multiplier after 1. Even the larger prefix lookahead used in the replay is far below \(11q\). Verify the leading 1 through fold 40 directly; all later rows preserve it since \(|1-0|=|1-2|=1\).

For sharpness, take a nonbinary cell at fold 39 in any extremal four-deletion pattern. Its actual old-site dependency spans at most 44 old gaps, hence at most 198. Translate by a multiple of \(7\#\) to put the four named deleted sites on the four distinct primes, using CRT, and take the translate beyond the retained primes. The \(2q\) separation prevents any additional deletion in that witness. Thus fold 39 fails in the tail for **each** specified bank. The threshold on prime size is sufficient, not claimed necessary.

## A separate lower bound as the number of extra primes grows

There is no common lock depth as the deletion budget \(k\) grows, even on this fixed base wheel. Merge \(k+1\) adjacent gaps and choose the right reference slot to be zero, so the initial merged height is \((210/48)k+O(1)\). The rightmost exceptional entry satisfies \(H_{t+1}=|H_t-b_t|\), where \(b_t\) is the single base-column value. The replay checks that this column has a repeating 48-fold block after fold 16 with total drive 28. Hence \(H_t\ge H_0-(28/48)t-O(1)\). The worst required lock depth is at least \((15/2)k-O(1)\). For any finite witness, extremely large added primes can realize an isolated adjacent-deletion block by the same CRT argument. This is a lower bound, not a theorem that every \(k\)-prime bank locks.

## Exact replay

```js

function run(ps,k,old,B){
 let g=[2];for(const p of ps.slice(1)){let s=1,v=0;const h=[];for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){h.push(v);v=0;}}g=h;}
 const n=g.length,mod=x=>(x%n+n)%n,rows=[Uint16Array.from(g)],mx=[Math.max(...g)];
 for(let t=1;t<=B;t++){const a=rows[t-1],r=a.map((x,i)=>Math.abs(x-a[(i+1)%n]));rows.push(r);mx.push(Math.max(...r));}
 const gaps=[0], hist=new Map, buf=[new Uint16Array(2*B+32),new Uint16Array(2*B+32)];
 let best=0,win=[],count=0,bad=0,first=null,tops=[];
 function check(i){
  let X=buf[0],Y=buf[1],h=0,v=0,l=0,S=gaps.at(-1);
  for(let j=0;j<=S+1;j++){v+=g[(i+j)%n];if(gaps[l]===j)l++;else{X[h++]=v;v=0;}}
  let t=0,right=(i+S+2)%n;
  for(;;t++){
   if(mx[t]<=2){let j=0;while(j<h&&X[j]<=2)j++;if(j===h)break;}
   if(t===B){bad++;first??=[i,[...gaps],[...X.slice(0,h)]];break;}
   const r=rows[t];Y[0]=Math.abs(r[mod(i-t-1)]-X[0]);
   for(let j=1;j<h;j++)Y[j]=Math.abs(X[j-1]-X[j]);
   Y[h]=Math.abs(X[h-1]-r[right]);h++;
   const Z=X;X=Y;Y=Z;
  }
  count++;hist.set(t,(hist.get(t)??0)+1);if(t>best){best=t;win=[i,[...gaps]];tops=[];}if(t===best)tops.push([i,[...gaps]]);
 }
 function choose(j){if(gaps.length===k){for(let i=0;i<n;i++)check(i);return;}
  for(;j<=old+k-1;j++){gaps.push(j);choose(j+1);gaps.pop();}}
 choose(1);
 let span=0;for(let i=0;i<n;i++){let v=0;for(let j=0;j<best+k+1;j++)v+=g[(i+j)%n];span=Math.max(span,v);}
 let p=ps.at(-1),pre=1,i=0;while(pre<=p)pre+=g[i++%n];
 for(let t=0;t<best+k;t++)pre+=g[(i+t)%n];
 return {ps,k,old,B,n,best,win,count,bad,first,span,pre,tops,hist:[...hist].sort((a,b)=>a[0]-b[0])};
}
const o=run([2,3,5,7],4,36,60);
if(o.best!==40||o.count!==438672||o.bad||o.pre!==197||
 JSON.stringify(o.tops)!=="[[26,[0,1,2,9]],[26,[0,1,2,10]],[10,[0,7,8,9]],[9,[0,8,9,10]]]")throw Error("four-defect census");
let h=[2];for(const p of [3,5,7]){let s=1,v=0,b=[];for(let j=0;j<p;j++)for(const x of h){v+=x;s=(s+x)%p;if(s){b.push(v);v=0;}}h=b;}
const size=t=>Math.max(...h.map((_,i)=>Array.from({length:t},(_,j)=>h[(i+j)%48]).reduce((a,b)=>a+b)));
if(size(44)!==198||size(45)!==202||h.reduce((a,b)=>a+b)!==210)throw Error("window");
let a=h,at16=null,total=0;for(let t=0;t<=64;t++){
 if(t===16)at16=a.join();
 if(t===64&&a.join()!==at16)throw Error("clock");
 if(t>=16&&t<64)total+=a[0];
 a=a.map((x,i)=>Math.abs(x-a[(i+1)%48]));
}
if(total!==28)throw Error("right clock");
let old=[2,3,5,7],x=1,j=0;
while(x<=7)x+=h[j++%48];
for(let q=0;q<48;q++){old.push(x);x+=h[j++%48];}
let w=old.slice(1).map((x,i)=>x-old[i]);
for(let t=0;t<=40;t++){if(w[0]!==1)throw Error("anchored prefix");w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}

```