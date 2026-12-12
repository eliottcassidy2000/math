# Gap-14 Gilbreath cones enter the ternary alphabet at depth 83

Every half-gap apex of depth 83 or later in a block of consecutive odd primes with ordinary gaps at most 14 lies in \(\{0,1,2\}\). A residue-admissible word at depth 82 still reaches 3, so the cutoff is sharp for the residue model. The witness is not claimed to occur in actual primes. This sharpens [Cauchy’s depth-100 bound](https://github.com/eliottcassidy2000/math/commit/f42476a0aa77ddf3ccb30ac4ea185005e06a4404). This is not binary entry and does not cover larger gaps.

## Two ancestor branches

Write \(Dg_i=|g_{i+1}-g_i|\). The [height-four cutoff](https://github.com/eliottcassidy2000/math/commit/e0cca0d97bde9b7d3da42851774e6e90d325fbda) bounds every row from 3 by 4 and every row from 51 by 3 for blocks above the small sieve primes. A late apex 3 requires a \(\{0,3\}\) ancestor strip in row 51 by maximum rigidity. Wherever the trace goes one row back, all parents are congruent modulo 3 and at least two differ by 3. Thus either the parent is again \(\{0,3\}\)-valued or it is \(\{1,4\}\)-valued and contains a 4. We stay in the first branch down to row 3, or stop at a shifted row \(j\), \(3\le j\le50\).

The flat branch uses a rolling three-gap state on the wheel through 13, requiring each newly completed row-3 cell to be 0 or 3. The graph is acyclic: the wheel has an 11-step hole in half-gap coordinates, larger than the cap 7. 

For the shifted branch, mark the first 4 at its depth \(j\). Its own cone has \(j+1\) gaps. Row 3 within that cone must be in \(\{0,4\}\) by maximum rigidity. Enumerate those cones with the same wheel matrix, now using alphabet \(\{0,4\}\), and keep exactly the residue-tagged words with admissible positions and a final Pascal bit of 1. This produces 257,834 tagged anchors. Grow the left wing with row-\(j\) output 1 only and the right wing with output 1 or 4. A new window of \(j+1\) gaps cannot cross both ends of the anchor, so the available lengths are independent on the fixed wheel.

## Coupling the two wings

Local legality on the wheel is not enough for global admissibility. For each of 17, 19, 23, 29 and 31 keep the bit mask of occupied residues of the raw positions relative to the fixed anchor start. A left extension adds a negative position, a right extension a positive one. Reject as soon as the union fills any residue mask. No later extension can undo that. Further primes up to the number of sites are checked at the terminal word. This uses the same criterion as one full CRT check but avoids repeatedly extending already impossible pairs of wings.

If \(b_i\) marks the 4s in the shifted row, then the terminal apex is \(3(D^{T-j}b)_0\) at depth \(T>j\): the translation by 1 disappears on the first difference. The replay checks the terminal value in the original unsigned triangle. The last shifted row is unique because every later row belongs to \(\{0,3\}\); it also cannot occur in the flat branch.

For the deepest anchors, the replay uses Cauchy’s right-edge difference vector to append a gap in linear rather than quadratic time. If the old edge is `e`, the new edge has `b_0=g` and `b_{i+1}=|b_i-e_i|`; the last entry is the next required output. On the left, reverse the rolling window first.

## Census and sharpness

The flat branch contributes zero admissible words at both depths. The only shifted branch that survives full residue admissibility is `j=20`: at depth 82 all 72 surviving words reach apex 3; at depth 83 all 30 surviving words have apex 0. Thus the final Pascal comparison, not the sieve alone, establishes the sharp cutoff.

A depth-82 witness is:

    12343216365612345676236132726343327212765456765612165676542367323423613654321276543

Its ordinary span is 656. All marked sites are residue-admissible, and the exact apex is 3. Small odd prime starts, where equality to a sieve prime could otherwise cause an exception, are checked directly. Since \(\{0,1,2\}\) is closed under absolute differences, the target cutoff propagates.

## Exact replay

```js
const W=15015,N=W*17,P=[3,5,7,11,13,17],V=new Uint8Array(N).fill(1);
for(const p of P)for(let x=(p-1)/2;x<N;x+=p)V[x]=0;
const ring=(x,n)=>(x+n)%n, val=w=>{const a=w.slice();for(let k=a.length-1;k;k--)for(let i=0;i<k;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]};
function elig(n){const a=new Uint8Array(n).fill(1);for(const p of P.filter(p=>n%p===0))for(let x=(p-1)/2;x<n;x+=p)a[x]=0;return a;}
const VW=elig(W), primes=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251];
function admitted(w,min=17){const a=[0];for(const g of w)a.push(a.at(-1)+g);return !primes.some(p=>p>=min&&p<=a.length&&new Set(a.map(x=>x%p)).size===p);}
const z3=(a,b,c,d)=>Math.abs(Math.abs(Math.abs(a-b)-Math.abs(b-c))-Math.abs(Math.abs(b-c)-Math.abs(c-d)));
function make(n,h){
 const U=elig(n);
 function* step(x,a,b,c){for(let d=1;d<=7;d++){const y=ring(x+d,n);if(!U[y])continue;const z=z3(a,b,c,d);if(z===0||z===h)yield[y,d,+(z===h)];}}
 function* starts(){
  for(let x=0;x<n;x++)if(U[x])for(let a=1;a<=7;a++)if(U[ring(x+a,n)])for(let b=1;b<=7;b++)if(U[ring(x+a+b,n)])for(let c=1;c<=7;c++)if(U[ring(x+a+b+c,n)])yield[x,ring(x+a+b+c,n),a,b,c];
 }
 return{step,starts};
}
function flat(n,h){
 const {step,starts}=make(n,h),M=new Map();
 function f(x,a,b,c){const k=x*512+64*a+8*b+c;if(M.has(k))return M.get(k);
  let z=0;for(const [y,d] of step(x,a,b,c))z=Math.max(z,1+f(y,b,c,d));M.set(k,z);return z;}
 let mx=0;for(const [x,y,a,b,c] of starts())mx=Math.max(mx,3+f(y,a,b,c));return[mx,M.size];
}
function bank(){
 const {step,starts}=make(W,4),A=Array.from({length:51},()=>[]),cache=new Map();
 let total=0;
 function go(x,y,w,b){
  const k=w.length-3;
  if(k && b[k-1]>=0){
   const n=k-1;let one=0;
   for(let t=n;;t=(t-1)&n){one^=b[t];if(!t)break;}
   if(one){const s=w.join("");let ok=cache.get(s);
    if(ok===undefined){ok=admitted(w);cache.set(s,ok);}if(ok)A[w.length-1].push([x,w.slice()]);}
  }
  if(w.length===51)return;
  const u=w.length;
  for(const [z,d,e] of step(y,w[u-3],w[u-2],w[u-1])){w.push(d);b.push(e);go(x,z,w,b);w.pop();b.pop();}
 }
 for(const [x,y,a,b,c] of starts())go(x,y,[a,b,c],[]);
 return A;
}

function flatPrune(lo,hi){
 const {step,starts}=make(W,3),memo=new Map(),Q=[17,19,23,29,31],
   F=Q.map(p=>2**p-1),rows=Array.from({length:hi+1},()=>({ok:new Set(),high:0,w:null}));
 function ext(x,a,b,c){
  const k=x*512+64*a+8*b+c;if(memo.has(k))return memo.get(k);
  let m=0;for(const [y,d] of step(x,a,b,c))m=Math.max(m,1+ext(y,b,c,d));memo.set(k,m);return m;
 }
 function scan(x,a,b,c,w,o,B){
  if(w.length-1>=lo&&admitted(w,37)){
   const r=rows[w.length-1],k=w.join("");if(!r.ok.has(k)){r.ok.add(k);if(val(w)===3){r.high++;r.w??=k;}}
  }
  if(w.length===hi+1)return;
  for(const [y,d] of step(x,a,b,c))if(w.length+ext(y,b,c,d)>=lo){
   const u=o+d,C=B.map((m,i)=>m|(1<<(u%Q[i])));if(C.some((m,i)=>m===F[i]))continue;
   w.push(d);scan(y,b,c,d,w,u,C);w.pop();
  }
 }
 let top=0;for(const [x,y,a,b,c] of starts()){
  const m=2+ext(y,a,b,c);top=Math.max(top,m);if(m<lo)continue;
  const B=Q.map(p=>1|(1<<(a%p))|(1<<((a+b)%p))|(1<<((a+b+c)%p)));
  scan(y,a,b,c,[a,b,c],a+b+c,B);
 }
 return {top,rows:rows.slice(lo).map(({ok,high,w},i)=>[i+lo,ok.size,high,w])};
}

function exactShift(A,lo,hi,J=3,K=50){
 const Q=[17,19,23,29,31],F=Q.map(q=>2**q-1),stats=[];
 function add(B,x){
  if(!B)return null;const X=B.map((m,i)=>m|(1<<((x%Q[i]+Q[i])%Q[i])));
  return X.some((z,i)=>z===F[i])?null:X;
 }
 for(let j=J;j<=K;j++){
  const C=new Map(),memo=[new Map(),new Map()],rows=Array.from({length:hi+1},()=>({ok:new Set(),high:0,ex:null}));let top=0;
  function* step(x,b,d){
   for(let g=1;g<=7;g++){
    const y=ring(x+d*g,W);if(!VW[y])continue;const v=[...b,g],s=v.join("");let z=C.get(s);
    if(z===undefined){z=val(v);if(C.size<850000)C.set(s,z);}
    if(z===1||(d===1&&z===4))yield[y,v.slice(1),g];
   }
  }
  function reach(x,c,d){
   const M=memo[(1+d)/2],k=x+":"+c.join("");if(M.has(k))return M.get(k);
   let z=0;for(const [y,v] of step(x,c,d))z=Math.max(z,1+reach(y,v,d));M.set(k,z);return z;
  }
  function right(x,c,h,B,k,w){
   const d=w.length-1;
   if(d>=lo){
    const r=rows[d],s=w.join("");
    if(!r.ok.has(s)&&admitted(w,37)){r.ok.add(s);if(val(w)===3){r.high++;r.ex??=s;}}
   }
   if(d===hi)return;
   for(const [y,v,g] of step(x,c,1)){
    const M=add(B,h+g);if(M&&(!k||reach(y,v,1)>=k-1)){
     w.push(g);right(y,v,h+g,M,Math.max(0,k-1),w);w.pop();
    }
   }
  }
  function left(x,c,h,B,k,pre,w,y,b,s){
   if(pre.length>=k)right(y,b,s,B,Math.max(0,lo-j-pre.length),pre.slice().reverse().concat(w));
   if(j+pre.length===hi)return;
   for(const [z,v,g] of step(x,c,-1)){
    const M=add(B,h-g);if(M&&(pre.length+1>=k||pre.length+1+reach(z,v,-1)>=k)){
     pre.push(g);left(z,v,h-g,M,k,pre,w,y,b,s);pre.pop();
    }
   }
  }
  for(const [x,w] of A[j]){
   let s=0,B=Q.map(()=>1);for(const g of w){s+=g;B=add(B,s);}if(!B)throw Error("anchor");
   const y=ring(x+s,W),b=w.slice(-j),c=w.slice(0,j).reverse(),p=reach(x,c,-1),q=reach(y,b,1);top=Math.max(top,j+p+q);
   if(j+p+q>=lo)left(x,c,0,B,Math.max(0,lo-j-q),[],w,y,b,s);
  }
  const r=[j,top,rows.map(({ok,high,ex},T)=>[T,ok.size,high,ex]).filter(z=>z[1])];stats.push(r);console.log(JSON.stringify(r));
 }
 return stats;
}

function deepShift(A,lo,hi,J=33,K=50){
 const Q=[17,19,23,29,31],F=Q.map(q=>2**q-1),stats=[];
 function add(B,x){const X=B.map((m,i)=>m|(1<<((x%Q[i]+Q[i])%Q[i])));return X.some((z,i)=>z===F[i])?null:X;}
 function edge(a){const r=[];for(let u=a;u.length;u=u.slice(1).map((v,i)=>Math.abs(v-u[i])))r.push(u.at(-1));return r;}
 for(let j=J;j<=K;j++){
  const rows=Array.from({length:hi+1},()=>({ok:new Set(),high:0,ex:null}));let vis=0;
  function moves(x,e,d,fn){
   for(let g=1;g<=7;g++){const y=ring(x+d*g,W);if(!VW[y])continue;const b=[g];
    for(let i=0;i<j-1;i++)b.push(Math.abs(b[i]-e[i]));
    const z=Math.abs(b[j-1]-e[j-1]);if(z===1||(d===1&&z===4))fn(y,b,g);
   }
  }
  function right(x,c,h,B,w){
   vis++;const d=w.length-1;
   if(d>=lo){const r=rows[d],s=w.join("");if(!r.ok.has(s)&&admitted(w,37)){r.ok.add(s);if(val(w)===3){r.high++;r.ex??=s;}}}
   if(d===hi)return;
   moves(x,c,1,(y,v,g)=>{const M=add(B,h+g);if(M){w.push(g);right(y,v,h+g,M,w);w.pop();}});
  }
  function left(x,c,h,B,p,w,y,b,s){
   vis++;right(y,b,s,B,p.slice().reverse().concat(w));
   if(j+p.length===hi)return;
   moves(x,c,-1,(z,v,g)=>{const M=add(B,h-g);if(M){p.push(g);left(z,v,h-g,M,p,w,y,b,s);p.pop();}});
  }
  for(const [x,w] of A[j]){
   let s=0,B=Q.map(()=>1);for(const g of w){s+=g;B=add(B,s);if(!B)throw Error("anchor");}
   const y=ring(x+s,W),b=edge(w.slice(-j)),c=edge(w.slice(0,j).reverse());left(x,c,0,B,[],w,y,b,s);
  }
  const r=[j,vis,rows.map(({ok,high,ex},T)=>[T,ok.size,high,ex]).filter(z=>z[1])];stats.push(r);console.log(JSON.stringify(r));
 }
 return stats;
}

const A=bank();
if(A.reduce((n,b)=>n+b.length,0)!==257834)throw Error("anchor count");
const flatCheck=flatPrune(82,83);
if(flatCheck.rows.some(r=>r[1]!==0))throw Error("flat branch");
const levels=exactShift(A,82,83,3,32).concat(deepShift(A,82,83,33,50));
const nonzero=levels.flatMap(([j,_,rows])=>rows.map(r=>[j,...r.slice(0,3)]));
if(JSON.stringify(nonzero)!==JSON.stringify([[20,82,72,72],[20,83,30,0]]))throw Error("shifted census");
const witness="12343216365612345676236132726343327212765456765612165676542367323423613654321276543",g=[...witness].map(Number);
if(g.length!==83||val(g)!==3||g.reduce((s,h)=>s+2*h,0)!==656||!admitted(g)||!P.slice(0,5).every(q=>{
 let x=0;const s=new Set([0]);for(const h of g){x=(x+h)%q;s.add(x);}return s.size<q;
}))throw Error("sharp witness");
const smallPrimes=[];for(let p=2;p<=2000;p++)if(smallPrimes.every(q=>p%q))smallPrimes.push(p);
for(let i=1;smallPrimes[i]<=83;i++){
 const g=smallPrimes.slice(i+1,i+85).map((p,j)=>(p-smallPrimes[i+j])/2);
 if(g.length!==84||(Math.max(...g)<=7&&val(g)>2))throw Error("small starts");
}
console.log("verified");
```
