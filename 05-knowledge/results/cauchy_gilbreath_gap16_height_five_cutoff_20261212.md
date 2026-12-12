# Gap-sixteen Gilbreath cones lose height five at depth 100

**Theorem.** Every window of 101 consecutive prime gaps at most 16 has half-gap apex in {0,1,2,3,4}. The cutoff 100 is sharp for full prime-residue admissibility; the depth-99 witness below is not known to occur among actual consecutive primes. This does not give binary entry or prove Gilbreath.

## Two flat gap graphs

Let \(D(a)_i=|a_{i+1}-a_i|\) and normalize the initial gaps to 1 through 8. Nemenyi's [eight-cycle height-six theorem](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f) bounds row 2 by 6 and every row from 34 on by 5. For prime starts above 3, row 1 cannot contain 6: the pairs (1,7) and (2,8) each spend all three mod-3 site residues.

Suppose a later apex is 5. If no row at or after row 2 in this cone contains a 6, maximum rigidity forces its whole row-2 interval into {0,5}. Its row-1 ancestors have one class mod 5, with a pair of values differing by 5. Since 6 is unavailable, the only possibilities for row 1 are {0,5} or {2,7}. These give explicit raw gap graphs:

- {0,5}: loops and the three disjoint links (1,6), (2,7), (3,8).
- {2,7}: exactly the path 7–5–3–1–8–6–4–2.

The replay enumerates the equivalent row-2 {0,5} graph directly, with wheel states for the start residue and two gaps. It has 41,360 states, 29,251 transitions, and longest path 33 transitions before higher-prime tests. Exact admissibility and the terminal Pascal bit give 202,041 prefix visits and last height 5 at depth **10**, with six fully admissible words attaining it. The long all-zero-output paths do not witness height five.

## Anchored branch

Otherwise let \(j\) be the last row containing a 6. Then \(2\le j\le33\). Row \(j+1\) is in {0,5}, so row \(j\) is in {1,6}. Mark its **leftmost 6**, fixing a length-\((j+1)\) raw anchor. The previous eight-cycle graph enumerates every such anchor, with its starting residue mod 15015 and exact Pascal read: **44,810** residue-tagged anchors. In the inner anchor bank, row 1 is \(1+6b\); the closing link between 1 and 8 sets \(b=1\) and the other seven links set \(b=0\).

For each anchor, the left wing has row-\(j\) value 1, while the right has value 1 or 6. Memoized wheel lengths use the outgoing edge vector (reverse the gaps for the left wing). Appending \(g\) gives \(b_0=g\) and \(b_{i+1}=|b_i-e_i|\), where \(e\) is the previous chronological edge vector. The last component reads the new row-\(j\) value. Every walk lies within one wheel component because the wheel has a half-gap of 11, larger than the cap 8. This makes the length recursion acyclic.

Track occupied prime-site residue masks for 17,19,23,29,31 across both wings, stopping when any mask fills. At depth 100 the full sweep has **27,089,944** wing visits and **39,067,681** memoized length states across levels. The five masks leave precisely **256** residue-tagged paths, all with \(j=14\). All 256 would give height 5 by terminal comparison, but **every one exhausts at least one additional prime modulus**, so none is fully admissible. This case really needs the arithmetic test, not just a zero Pascal bit. For actual prime starts above 101 the rejection is valid. Direct enumeration finds no qualifying 101-gap window starting at an odd prime through 101. The alphabet [0,4] is closed under differences, which propagates the bound.

## Sharpness in the residue model

At depth 99, the \(j=14\) branch alone has 608 tagged paths passing the first five masks and Pascal; 80 pass every further residue test. One explicit half-gap word is:

```text
5781234323456787663387878187632766536181272127876815672121276545663783438783612348376543816323456435
```

It has 100 gaps, ordinary span 946, and literal apex 5. Its height-five comparison on row 14 starts with 1,6,6, then all ones. Thus at internal depth \(99-14=85\), position 1 is tapped and position 2 is not. This admissible word does not establish prime realization; it separates the two integer depths of the residue model.

## Replay

The sweep is separated by anchor depth and can take several minutes.

```js

const P=[3,5,7,11,13],W=P.reduce((x,y)=>x*y,1),U=new Uint8Array(W).fill(1);
for(const p of P)for(let x=(p-1)/2;x<W;x+=p)U[x]=0;
const Q=[];for(let p=2;p<=600;p++)if(Q.every(q=>p%q))Q.push(p);
function good(w){
 const x=[0];for(const g of w)x.push(x.at(-1)+g);
 return !Q.some(p=>p>13&&p<=x.length&&new Set(x.map(y=>y%p)).size===p);
}
function value(g){const a=g.slice();for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}

function anchors6(){
 const A=Array.from({length:34},()=>[]);const bits=[],w=[];
 function go(y,g,s){
  const j=w.length-1;
  if(j>=2){let b=0,k=j-1;for(let t=k;;t=(t-1)&k){b^=bits[t];if(!t)break;}if(b)A[j].push({x:s,w:[...w]});}
  if(j===33)return;
  for(let h=1;h<=8;h++){
   const z=(y+h)%W,e=Math.abs(h-g);if(!U[z]||(e!==1&&e!==7))continue;
   w.push(h);bits.push(+(e===7));if(good(w))go(z,h,s);bits.pop();w.pop();
  }
 }
 for(let x=0;x<W;x++)if(U[x])for(let g=1;g<=8;g++)if(U[(x+g)%W]){w.push(g);go((x+g)%W,g,x);w.pop();}
 return A;
}
function edge(a){const e=[];for(let x=a;x.length;x=x.slice(1).map((z,i)=>Math.abs(z-x[i])))e.push(x.at(-1));return e;}
function flat5(){
 const id=(x,a,b)=>x*64+(a-1)*8+b-1,G=new Map();
 for(let x=0;x<W;x++)if(U[x])for(let a=1;a<=8;a++)if(U[(x+a)%W])for(let b=1;b<=8;b++)if(U[(x+a+b)%W]){
  const y=(x+a)%W,L=[];for(let c=1;c<=8;c++)if(U[(x+a+b+c)%W]){const z=Math.abs(Math.abs(a-b)-Math.abs(b-c));if(z===0||z===5)L.push([id(y,b,c),c,+(z===5)]);}
  G.set(id(x,a,b),L);
 }
 const N=new Map(), indeg=new Map([...G.keys()].map(k=>[k,0]));let edges=0;
 for(const l of G.values())for(const [v] of l){indeg.set(v,1+indeg.get(v));edges++;}
 let longest=0;const queue=[...G.keys()].filter(k=>!indeg.get(k));for(let i=0;i<queue.length;i++)for(const [v] of G.get(queue[i])){
  const n=1+(N.get(queue[i])??0);N.set(v,Math.max(N.get(v)??0,n));longest=Math.max(longest,n);indeg.set(v,indeg.get(v)-1);if(!indeg.get(v))queue.push(v);
 }
 if(queue.length!==G.size)throw Error("cycle");
 let max=0,nraw=0,amax=0;const bank=new Set(),sites=[],bits=[],w=[];
 function go(k){
  if(++nraw>2e7)throw Error("limit");
  for(const [v,g,b] of G.get(k)){
   const s=sites.at(-1)+g,n=bits.length;sites.push(s);if(Q.some(p=>p>13&&p<=sites.length&&new Set(sites.map(x=>x%p)).size===p)){sites.pop();continue;}
   bits.push(b);w.push(g);amax=Math.max(amax,n+2);let r=0;for(let t=n;;t=(t-1)&n){r^=bits[t];if(!t)break;}
   if(r&&n+2>=max){if(n+2>max){max=n+2;bank.clear();}bank.add(w.join(""));}
   go(v);bits.pop();w.pop();sites.pop();
  }
 }
 for(const k of G.keys()){const a=(k%64/8|0)+1,b=k%8+1;w.push(a,b);sites.push(0,a,a+b);go(k);w.length=0;sites.length=0;}
 return {vertices:G.size,edges,longest,nraw,amax,max,bank:[...bank].sort()};
}

function marked6(A,start,end,T=100){
 const P=[3,5,7,11,13],N=15015,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0,max=0;const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,fn){
    for(let g=1;g<=8;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if(z===1||(dir===1&&z===6))fn(y,ep,g,z);
    }
   }
   function len(x,e,d){
     const M=d===1?memoR:memoL,k=x+":"+e.join("");if(M.has(k))return M.get(k);let b=0;
     moves(x,e,d,(y,ep)=>b=Math.max(b,1+len(y,ep,d)));M.set(k,b);return b;
   }
   for(const {x,w} of A[j]){
    const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
    const init=Q.map(p=>s.reduce((a,b)=>a|(1<<(b%p)),0));
    const re=edge(w.slice(-j)),le=edge(w.slice(0,j).reverse());
    const n=s.at(-1),rx=(x+n)%N;
    const rm=j<=33?len(rx,re,1):h;if(j<=33)max=Math.max(max,j+rm+len(x,le,-1));
    function left(y,e,k,m,L){
      if(j<=33&&L+len(y,e,-1)+rm<h)return;
      if(++vis>8000000)throw Error("limit "+j);
      function right(y,e,k,m,R,par){
        if(j<=33&&L+R+len(y,e,1)<h)return;
        if(++vis>8000000)throw Error("limit "+j);
        if(L+R===h){paths++;hit+=par;return;}
        moves(y,e,1,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===6?opts[L+R+1]:0));});
      }
      if(L+rm>=h)right(rx,re,n,m,0,opts[L]);
      if(L<h)moves(y,e,-1,(z,f,g)=>{const p=k-2*g,b=step(m,p);if(b)left(z,f,p,b,L+1);});
    }
    left(x,le,0,init,0);
   }
   out.push({j,paths,hit,vis,max,memo:memoL.size+memoR.size});
 }
 return out;
}
function marked6Actual(A,start,end,T=100){
 const P=[3,5,7,11,13],N=15015,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0,max=0,actual=0,witness=null;const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,fn){
    for(let g=1;g<=8;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if(z===1||(dir===1&&z===6))fn(y,ep,g,z);
    }
   }
   function len(x,e,d){
     const M=d===1?memoR:memoL,k=x+":"+e.join("");if(M.has(k))return M.get(k);let b=0;
     moves(x,e,d,(y,ep)=>b=Math.max(b,1+len(y,ep,d)));M.set(k,b);return b;
   }
   for(const {x,w} of A[j]){
    const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
    const init=Q.map(p=>s.reduce((a,b)=>a|(1<<(b%p)),0));
    const re=edge(w.slice(-j)),le=edge(w.slice(0,j).reverse());
    const n=s.at(-1),rx=(x+n)%N;
    const rm=j<=33?len(rx,re,1):h;if(j<=33)max=Math.max(max,j+rm+len(x,le,-1));
    function left(y,e,k,m,L,lg=[]){
      if(j<=33&&L+len(y,e,-1)+rm<h)return;
      if(++vis>8000000)throw Error("limit "+j);
      function right(y,e,k,m,R,par,rg=[]){
        if(j<=33&&L+R+len(y,e,1)<h)return;
        if(++vis>8000000)throw Error("limit "+j);
        if(L+R===h){paths++;hit+=par;if(par){const a=[...lg].reverse().concat(w,rg);if(good(a)){if(value(a)!==5)throw Error("literal");actual++;witness??=a.join("");}}return;}
        moves(y,e,1,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===6?opts[L+R+1]:0),[...rg,g]);});
      }
      if(L+rm>=h)right(rx,re,n,m,0,opts[L]);
      if(L<h)moves(y,e,-1,(z,f,g)=>{const p=k-2*g,b=step(m,p);if(b)left(z,f,p,b,L+1,[...lg,g]);});
    }
    left(x,le,0,init,0);
   }
   out.push({j,paths,hit,vis,max,actual,witness,memo:memoL.size+memoR.size});
 }
 return out;
}
const A=anchors6().map(x=>x.map(t=>({...t,x:(2*t.x+1)%W})));
if(A.reduce((a,x)=>a+x.length,0)!==44810)throw Error("height-six anchor census");
const F=flat5();if(F.max!==10||F.bank.length!==6||F.nraw!==202041)throw Error("flat census");
const R=marked6(A,2,33,100);
const totals=R.reduce((a,r)=>[a[0]+r.paths,a[1]+r.hit,a[2]+r.vis,a[3]+r.memo],[0,0,0,0]);
if(String(totals)!=="256,256,27089944,39067681"||String(R.filter(r=>r.paths).map(r=>r.j))!=="14")
 throw Error("depth-100 sweep");
const [C]=marked6Actual(A,14,14,100),[B]=marked6Actual(A,14,14,99);
if(C.actual||B.actual!==80||B.hit!==608)throw Error("full residue screen");
const w=[..."5781234323456787663387878187632766536181272127876815672121276545663783438783612348376543816323456435"].map(Number);
const ws=[0];for(const g of w)ws.push(ws.at(-1)+g);
if(w.length!==100||ws.at(-1)!==473||value(w)!==5||Q.some(p=>p<=ws.length&&new Set(ws.map(v=>v%p)).size===p))throw Error("sharp witness");
for(let i=1;Q[i]<=101;i++){
 const a=Q.slice(i+1,i+102).map((p,j)=>(p-Q[i+j])/2);
 if(a.length!==101||a.every(g=>g<=8))throw Error("small starts");
}
console.log({totals,depth100:C,depth99:B});
```
