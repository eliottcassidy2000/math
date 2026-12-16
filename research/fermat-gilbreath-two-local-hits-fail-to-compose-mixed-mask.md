# Two local mixed-mask hits do not compose at the original wall

The published [width-eight 770-gap tape](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md) is all-wheel admissible and has local depth-eight hits 160 and 560. At the **original left edge**, its depth-16 value is **320**, not the coarse prediction |160−560|=400. There is an exact rule for that second macro read at any dyadic width; it explains why preserving the first-hit address is not an intertwiner for a changing layout.

## A second macro step needs the entire opposite-edge trace

Use A(a)=(a,0) repeated and F(a)=(a,a) repeated, in blocks of dyadic width b≥4, with zero filler for this purely dynamical calculation. Add a common positive floor C before taking differences if desired; it disappears after the first difference. A scale K simply multiplies all positive-depth reads.

For three blocks with first seam A(a)→F(d), after two difference steps the entire first block is zero except for its two last positions, whose values are u=|a−d| and v=d. Its further b−2 steps give a block Z: evolve the isolated two-cell impulse (u,v) surrounded by zeros, with u,v initially at addresses b−2,b−1. It is safe to use zero padding for this computation: in the time-two row, the next seam is one full block later and no cone in Z sees it. For completeness the trailing pairs for A→A, F→F, F→A are respectively (u,0), (u,u), (u,|u−d|).

The next entry at time b is x=|d−e| for third letter e, independently of whether its mask is A or F. Let R_i be the rightmost entry of D^i Z for 0≤i<b. Rather than using |u−x|, the true depth-2b value is obtained by updating x ← |x−R_i| for i=0,…,b−1. This follows by appending one entry to Z: after every difference step all the entries except the last come from Z alone, and the last reads the old last against Z's current right edge.

For the width-eight example, in units of 40 the first seam pulse is (4,5) and R=(5,1,0,0,0,0,0,0). The second local read is x=14, so the original wall gives 14−5−1=8, not 10. Both the normal and mixed reads have the exact same first macro-step values and differ only after composing.

## Infinitely many all-wheel-admissible failures at each dyadic width

Let t=sum R_i. Whenever x≥t, the actual depth-2b value is x−t, while the macro value is x−u. The rightmost site of Z has a one-path cone back to v, so R_0=v. For 0<a<d this makes t≥d>u. Thus a sufficiently large third amplitude creates a strict defect at every width, with no need to assume any pattern in later R_i.

To make the construction admissible on all prime wheels, take letters a=1,d=5,e≡1 mod 3 with e sufficiently large, layout A–F–A, and C=K equal to the product of primes ≤3b+1 other than 3. All those primes divide every gap. At 3 the A blocks alternate the two unit steps and the F block is zero, so the normalized start 2 works throughout. There are only 3b+1 addresses, fewer than any unchecked prime. This gives infinitely many legal offset tuples with the defect at each width. It does not claim that an exact tuple is realized by consecutive primes or that Gilbreath fails.

As a second finite witness, fix letters (1,5,13), even C,K, C a unit mod 3, and require the first left exceedance of C+K at width 8 (equivalently C<3K). The exact minimum largest gap is 5110 at (C,K)=(560,350). The depth-16 value is 700 rather than 1400. This is a fixed-letter optimum, not a competitor to the 770 optimum with the third letter free.

## Exact replay

```js
const diff=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const left=x=>{const y=[];while(x.length){y.push(x[0]);x=diff(x);}return y;};
const advance=(x,n)=>{for(let i=0;i<n;i++)x=diff(x);return x;};
function pair(u,v,b){let X=[...Array(b-2).fill(0),u,v,...Array(b-2).fill(0)];return advance(X,b-2);}
function block(a,s,b){return Array.from({length:b},(_,i)=>s==='F'||i%2===0?a:0);}
function offsets(C,K,b){
 const q=[0];let x=0;
 for(let i=0;i<3*b;i++)q.push(x+=C+K*(i<b?(i%2?0:1):i<2*b?5:i%2?0:13));
 return q;
}
function primes(n){const P=[];for(let i=2;i<=n;i++)if(P.every(p=>p*p>i||i%p))P.push(i);return P;}
function opt(b,upper){
 let best=upper,R=[];const P=primes(3*b+1);
 for(let K=2;13*K+2<=best;K+=2)for(let C=2;C+13*K<=best&&C<3*K;C+=2){
  if(C%3===0||(C-K)%3)continue;
  const q=offsets(C,K,b);
  if(P.some(p=>new Set(q.map(x=>x%p)).size===p))continue;
  if(C+13*K<best){R=[];best=C+13*K;}R.push([C,K]);
 }return [best,R];
}
function origin(A){let x=0,M=1;for(const p of primes(A.length)){
 const S=new Set(A.map(y=>y%p));while(S.has((p-x%p)%p))x+=M;M*=p;
}return x;}
function ok(x){if(!x)throw Error("certificate failed");}
function trace(z){const R=[];while(z.length){R.push(z.at(-1));z=diff(z);}return R;}
for(const b of [4,8,16,32]){
 for(let a=0;a<8;a++)for(let d=0;d<8;d++)for(let e=0;e<14;e++){
  const u=Math.abs(a-d),v=d;
  let x=Math.abs(d-e);
  for(const g of trace(pair(u,v,b)))x=Math.abs(x-g);
  const g=[...block(a,'A',b),...block(d,'F',b),...block(e,'A',b)];
  ok(left(g)[2*b]===x);
 }
}
const t=[...block(1,'A',8),...block(5,'F',8),...block(19,'A',8)].map(v=>10+40*v);
ok(String(left(t).slice(0,17))==="50,40,0,0,0,0,0,0,160,40,0,0,0,0,0,0,320");
ok(JSON.stringify(opt(8,5110))==="[5110,[[560,350]]]");
console.log("Three-block pulse, two macro steps and fixed-letter wheel optimum verified.");
```
