# An exact interval compiler for the paired-star proposal decoder

Continue [the exact 91-probe result](hadamard_crt_phase_exact_91_paired_star_decoder_20261212.md). The alphabetic proposal tree need not be chosen by hand or by searching contiguous blocks of split leaves. For the two-lie phase family, all useful information along such a proposal path is a pair of **old bounds beside the current interval**, plus a count of left turns clipped at three. This gives an exact dynamic program for proposal trees whose finish uses the paired-star queries.

## Four endpoints, not a transcript

Let [L,H]⊆[0,r] be the current interval for the purported first-error index; r is the sentinel. Let L₂ be the preceding lower bound (or 0), H₂ the preceding upper bound (or r), and let l be the number of left turns, clipped at three. The path can be a lie for an index j<L only on a right-turn threshold; exactly one comparison fails there iff L₂≤j<L. Symmetrically the clean one-error candidates above H lie in H<j≤H₂. The sentinel's mismatch count is exactly the number of left turns, so its remaining allowance is 2−l. These facts use strict nesting of lower and upper bounds, not any probability on answers.

For a proposed threshold P with L<P≤H, the left successor is (L,P−1,L₂,H,min(3,l+1)), and the right is (P,H,L,H₂,l). The precise remaining transcript weight at depth t is
```
 N(t+1) + Σ_(j=L)^min(H,r−1) (r−1−j)
 + (L−L₂) + max(0,min(H₂,r−1)−H) + V(t,2−l),
```
where N=max(0,min(H,r−1)−L+1) and V is the binary ball volume (zero for no allowance). The terms respectively count in-interval singleton centers with one lie, honest pairs whose first index is in the interval, out-of-interval clean singletons, and the zero center. A leaf converts to the exact paired-star counts, splitting the upper singletons into paired groups and leaving the lower singletons alone. For a given horizon, try all thresholds whose two successor volumes fit; accept when both successors work. This is polynomial in r and horizon for this architecture: O(r⁴·t) interval keys up to the constant left-turn coordinate, with O(r) pivot choices, plus the reused paired-star solver.

## Certified neighboring cases

Scan the r bits once. The compiler finds a legal finish **at the ordinary sphere bound** for all of
```
 r=3; 5–6; 9–11; 15–18; 23–27; 35–42; 53–63; 79–94; 115–120.
```
This lists every success of this particular compiler for 2≤r≤120, not all possible successes of other architectures. At r=78 it reproduces 91 with 78 visited nonterminal interval keys and 577 paired-star memo states. In particular the exact 91, followed by the exact sphere-attaining range 92–107 (r=79–94), is a local defect, not a lasting one-query overhead.

```js
function Can(){
 const memo=new Map();
 const vol=(x,t)=>x<0?0:x===0?1:x===1?1+t:1+t+t*(t-1)/2;
 const solve=(a,b,d,e,f,t)=>{
 const n=a+b+2*d+(e>=0)+(f>=0);
 if(n<=1)return true;
 if(t<1||a+b+2*d+vol(e,t)+vol(f,t)>2**t)return false;
 const key=[a,b,d,e,f,t].join(",");if(memo.has(key))return memo.get(key);
 let v0=vol(e,t-1),v1=vol(f,t-1),m0=vol(e-1,t-1),m1=vol(f-1,t-1),cap=2**(t-1);
 function test(a1,b1,d1,a0,b0,d0,ye,yf){
   if(a1+b1+2*d1+(ye?v0:m0)+(yf?v1:m1)>cap||a0+b0+2*d0+(ye?m0:v0)+(yf?m1:v1)>cap)return false;
   return solve(a1,b1,d1,e-(ye?0:1),f-(yf?0:1),t-1)&&solve(a0,b0,d0,e-(ye?1:0),f-(yf?1:0),t-1);
 }
 // zero-only subcube, i ignored
 for(let u=0;u<=a;u++)for(let v=0;v<=b;v++)for(let w=0;w<=d;w++)
  if(test(u,v,w,a-u,b-v,d-w,true,true)){memo.set(key,true);return true;}
 // constrain i=1 or i=0
 for(let u=0;u<=a;u++)for(let w=0;w<=d;w++)
  if(test(u+w,0,0,a-u,b+w,d-w,false,true)){memo.set(key,true);return true;}
 for(let v=0;v<=b;v++)for(let w=0;w<=d;w++)
  if(test(0,v+w,0,a+w,b-v,d-w,true,false)){memo.set(key,true);return true;}
 // force a side coordinate to 1; selects single or pair of clean states, no centers
 if(a&&test(1,0,0,a-1,b,d,false,false)||b&&test(0,1,0,a,b-1,d,false,false)||
  d&&(test(1,0,0,a,b+1,d-1,false,false)||test(0,1,0,a+1,b,d-1,false,false)||test(0,0,1,a,b,d-1,false,false))){memo.set(key,true);return true;}
 memo.set(key,false);return false;
 };return {solve,memo};
}
function verify(r,leaves,bud){
 const first=new Map();
 for(let j=0;j<leaves.length;j++)for(let l=0;l<=leaves[j].length;l++){
 const s=leaves[j].slice(0,l);if(!first.has(s))first.set(s,j);}
 const {solve,memo}=Can(),bad=[];
 for(let i=0;i<=r;i++){
  const w=leaves[i],p=[...w].map((_,l)=>first.get(w.slice(0,l)+"1"));
  const dist=j=>p.reduce((n,x,l)=>n+ (+(j>=x)!==+w[l]),0);
  let a=i<r?r-1-i:0,b=0,d=0;
  for(let j=0;j<r;j++)if(i!==j&&dist(j)===1){if(j>i){d++;a--;}else b++;}
  let e=2-dist(r),f=i<r?1:-1;
  if(!solve(a,b,d,e,f,bud-w.length))bad.push({i,w,a,b,d,e,f,t:bud-w.length});
 }
 return {bad,count:memo.size};
}
function suffix(r,e){
 const b=r+1-e,m=Math.log2(b);
 return Array.from({length:b},(_,i)=>{
 const w=i.toString(2).padStart(m,"0");return i<b-e?[w]:[w+"0",w+"1"];
 }).flat();
}function optimalAlphabetic(r,budget){
 const {solve,memo}=Can(), W=new Map(), trace=new Map();
 const vol=(e,t)=>e<0?0:e===0?1:e===1?t+1:1+t+t*(t-1)/2;
 const cap=(L,H,L2,H2,nleft,t)=>{
  const h=Math.min(H,r-1);
  const f=Math.max(0,h-L+1);
  return f*(t+1)+f*(2*(r-1)-L-h)/2+(L-L2)+Math.max(0,Math.min(H2,r-1)-H)+vol(2-nleft,t);
 };
 function go(L,H,L2,H2,l,t) {
  if(t<0||cap(L,H,L2,H2,l,t)>2**t)return false;
  if(L===H){
   const j=L;
   const d=Math.max(0,Math.min(H2,r-1)-j);
   return solve(Math.max(0,r-1-j)-d,j-L2,d,2-l,j<r?1:-1,t);
  }
  const key=[L,H,L2,H2,l,t].join(",");if(W.has(key))return W.get(key);
  let c=[];
  for(let P=L+1;P<=H;P++){
   const a=cap(L,P-1,L2,H,Math.min(3,l+1),t-1),b=cap(P,H,L,H2,l,t-1);
   if(Math.max(a,b)<=2**(t-1))c.push([Math.abs(a-b),P]);
  }
  c.sort((a,b)=>a[0]-b[0]);
  for(const [_,P] of c)
   if(go(L,P-1,L2,H,Math.min(3,l+1),t-1)&&go(P,H,L,H2,l,t-1)){
    trace.set(key,P);W.set(key,true);return true;
   }
  W.set(key,false);return false;
 }
 const ok=go(0,r,0,r,0,budget);
 return {r,budget,ok,intervals:W.size,letters:memo.size,trace};
}
const scores=[];
for(let r=2;r<=120;r++){
 let q=r;while(2**(q-r)<q+1+q*(q-1)/2)q++;
 if(optimalAlphabetic(r,q-r).ok)scores.push(r);
}
console.log(scores);
console.log(optimalAlphabetic(78,13));
```
