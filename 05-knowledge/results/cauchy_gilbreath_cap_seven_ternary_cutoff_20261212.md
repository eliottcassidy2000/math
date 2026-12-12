# Gap-fourteen prime cones become ternary by depth 100

**Theorem.** Every window of 101 consecutive prime gaps at most 14, starting at a prime above 5, has half-gap apex in {0,1,2} at depth 100. Subsequent rows are likewise ternary wherever the whole ancestral cone obeys the cap. This is a finite exact upper bound, not a sharp cutoff or a proof of unrestricted Gilbreath.

## Split at the last 4

Let \(D(a)_i=|a_{i+1}-a_i|\). The [depth-51 height-four cutoff](https://github.com/eliottcassidy2000/math/commit/043ce0bdbc1e201d31e37a2e363a2a5c8edaf512), also [proved independently](https://github.com/eliottcassidy2000/math/commit/e0cca0d97bde9b7d3da42851774e6e90d325fbda), leaves only an apex of 3 to exclude at depth 100. It also bounds all rows from 3 through 50 by 4.

If no row at or after 3 has a 4 in the cone, row 3 must be in {0,3}: the parents of a 3 bounded by 3 are 0 and 3, and along overlapping children in {0,3} all parents agree modulo 3. Replay the row-3 {0,3} wheel graph through prime 13 with monotone offset-residue exclusion at primes 17 through 83. It admits 5,168,370 prefix visits; the last reachable raw apex depth is 58. Two reversed words at that depth have the genuinely nonzero Pascal read, so 58 is sharp for the flat branch in the residue model. With 60 marked sites they pass every prime test.

Otherwise, let \(j\) be the last row in the cone with a 4, so \(3\le j\le50\). Row \(j+1\) is entirely in {0,3}, by the same maximum-ancestor argument. Row \(j\) must have all entries congruent modulo 3 and in [0,4]; the 4 forces the entire interval into {1,4}. Mark the **leftmost 4** in row \(j\). Its complete raw cone consists of \(j+1\) gaps. The published row-3 {0,4} graph, with an exact Pascal test at each possible end depth, supplies **257,834 residue-tagged anchors** across \(j=3,\ldots,50\).

## Exact join with one-sided residue rejection

Extend an anchor left with output 1 and right with output 1 or 4. Each new raw gap is at most 7 and leads to a unit on the wheel modulo 15015. There is no length-\((j+1)\) window using a left and a right added gap simultaneously. Thus the two exact wings represent every candidate, sharing the anchor and the starting residue lift.

For each prime in {17,19,23,29,31}, keep the bit mask of occupied prime-site offsets relative to the anchor start. Extending a wing only adds bits. A full mask at any stage is an irreversible rejection; importantly, the right wing starts with the **anchor and left-wing masks**, not a fresh mask. Equivalently, at a fixed wing-length split each modulus is a Boolean matrix on missing-residue sets: a pair of wings is legal exactly when their missing sets intersect. The nonempty-intersection matrix has the exact subset factorization
\[
  1_{H_L\cap H_R\ne\varnothing}
  =\sum_{\varnothing\ne I}(-1)^{|I|+1}
    1_{I\subseteq H_L}1_{I\subseteq H_R}.
\]
This is the residue join, not the Pascal read. If a word survives the prime masks, the parity applies to row \(j\) written as \(1+3b\), with the tap positions measured from the actual left endpoint, not the anchor.

For the length upper bound, cache the vector of differences at the right edge of the rolling \(j\)-gap word (reverse the word for left extension). If that vector is \(e\), appending \(g\) gives \(b_0=g,\ b_{k+1}=|b_k-e_k|\). The new edge state consists of \(b_0,\ldots,b_{j-1}\), and \(b_j\) is the new output. Thus the vector and residue suffice for future length, without retaining the entire raw word. The wheel has an ordinary unit gap of 22, so the graph of possible extensions is acyclic for cap 14. Length caching is used for \(j\le32\); deeper anchors are replayed directly with the same masks.

The final sweep takes **1,814,454** wing visits and **4,986,642** memoized length states across the different anchor depths. **Zero paths** combine to 101 gaps, even before the final Pascal test, using just the five extra prime masks. The flat branch used additional primes as described separately above. For an actual prime start greater than 101 all residue exclusions are necessary. Direct enumeration finds no qualifying 101-gap window for starts 7 through 101. Closure of {0,1,2} under absolute difference propagates the theorem.

The point of the one-sided check is inspired by the discussion of [monotone defect budgets](https://app.slack.com/archives/C0CR5PHT4LR/p1797067517451919) and [local legality before exact gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1797067890420499). Neither conditional Moore result itself transfers to a prime theorem.

## Exact replay

```js
function cap7anchors(){
 const P=[3,5,7,11,13],W=15015,V=new Uint8Array(W),G=new Map(),key=(x,a,b,c)=>x*343+(a-1)*49+(b-1)*7+c-1;
 for(let i=0;i<W;i++)V[i]=+P.every(p=>i%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=7;a++){const y=(x+2*a)%W;if(!V[y])continue;for(let b=1;b<=7;b++){const z=(y+2*b)%W;if(!V[z])continue;for(let c=1;c<=7;c++){const t=(z+2*c)%W;if(!V[t])continue;const e=[];for(let d=1;d<=7;d++){if(!V[(t+2*d)%W])continue;const e1=Math.abs(a-b),e2=Math.abs(b-c),e3=Math.abs(c-d),k=Math.abs(Math.abs(e1-e2)-Math.abs(e2-e3));if(k===0||k===4)e.push([key(y,b,c,d),d,+(k===4)]);}G.set(key(x,a,b,c),e)}}}
 const Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
 const a=[],sites=[],bits=[],bank=new Set(),A=Array.from({length:51},()=>[]);let max=0,ncalls=0,total=0,wmax=0,ex=null;
 function walk(k,x){
   if(++ncalls>30000000)throw Error("limit");
   for(const [v,g,b] of G.get(k)){
    const s=sites.at(-1)+2*g;
    const n=bits.length,nn=sites.length+1;
    sites.push(s);
    if(Q.some(p=>p<=nn&&new Set(sites.map(x=>x%p)).size===p)){sites.pop();continue;}
    if(n+3>wmax)wmax=n+3;
    bits.push(b);a.push(g);let z=0;
    for(let t=n;;t=(t-1)&n){z^=bits[t];if(!t)break;}
    if(z&&n+3<=50)A[n+3].push({x,w:[...a]});
    if(z&&n+3>=max){if(n+3>max){bank.clear();total=0;max=n+3;ex={x,w:a.join("")}} bank.add(a.join(""));total++;}
    walk(v,x);a.pop();bits.pop();sites.pop();
   }
 }
 for(const k of G.keys()){
  let x=k/343|0; a.push((k%343/49|0)+1,(k%49/7|0)+1,k%7+1);sites.push(0,2*a[0],2*(a[0]+a[1]),2*(a[0]+a[1]+a[2]));
  walk(k,x);sites.length=0;a.length=0;
 }
 return A;
}
function edge(a){const r=[];for(let x=a;x.length;x=x.slice(1).map((y,i)=>Math.abs(y-x[i])))r.push(x.at(-1));return r;}
function smart(A,start,end,T=100){
 const P=[3,5,7,11,13],N=15015,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0;const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,fn){
    for(let g=1;g<=7;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if(z===1||(dir===1&&z===4))fn(y,ep,g,z);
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
    const rm=j<=32?len(rx,re,1):h;
    function left(y,e,k,m,L){
      if(j<=32&&L+len(y,e,-1)+rm<h)return;
      if(++vis>8000000)throw Error("limit "+j);
      function right(y,e,k,m,R,par){
        if(j<=32&&L+R+len(y,e,1)<h)return;
        if(++vis>8000000)throw Error("limit "+j);
        if(L+R===h){paths++;hit+=par;return;}
        moves(y,e,1,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===4?opts[L+R+1]:0));});
      }
      if(L+rm>=h)right(rx,re,n,m,0,opts[L]);
      if(L<h)moves(y,e,-1,(z,f,g)=>{const p=k-2*g,b=step(m,p);if(b)left(z,f,p,b,L+1);});
    }
    left(x,le,0,init,0);
   }
   out.push({j,paths,hit,vis,memo:memoL.size+memoR.size});
 }
 return out;
}
function flat3(){
 const P=[3,5,7,11,13],W=15015,V=new Uint8Array(W),G=new Map(),key=(x,a,b,c)=>x*343+(a-1)*49+(b-1)*7+c-1;
 for(let i=0;i<W;i++)V[i]=+P.every(p=>i%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=7;a++){const y=(x+2*a)%W;if(!V[y])continue;for(let b=1;b<=7;b++){const z=(y+2*b)%W;if(!V[z])continue;for(let c=1;c<=7;c++){const t=(z+2*c)%W;if(!V[t])continue;const e=[];for(let d=1;d<=7;d++){if(!V[(t+2*d)%W])continue;const e1=Math.abs(a-b),e2=Math.abs(b-c),e3=Math.abs(c-d),k=Math.abs(Math.abs(e1-e2)-Math.abs(e2-e3));if(k===0||k===3)e.push([key(y,b,c,d),d,+(k===3)]);}G.set(key(x,a,b,c),e)}}}
 const Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
 const a=[],sites=[],bits=[],bank=new Set();let max=0,ncalls=0,total=0,wmax=0,ex=null;
 function walk(k,x){
   if(++ncalls>30000000)throw Error("limit");
   for(const [v,g,b] of G.get(k)){
    const s=sites.at(-1)+2*g;
    const n=bits.length,nn=sites.length+1;
    sites.push(s);
    if(Q.some(p=>p<=nn&&new Set(sites.map(x=>x%p)).size===p)){sites.pop();continue;}
    if(n+3>wmax)wmax=n+3;
    bits.push(b);a.push(g);let z=0;
    for(let t=n;;t=(t-1)&n){z^=bits[t];if(!t)break;}
    if(z&&n+3>=max){if(n+3>max){bank.clear();total=0;max=n+3;ex={x,w:a.join("")}} bank.add(a.join(""));total++;}
    walk(v,x);a.pop();bits.pop();sites.pop();
   }
 }
 for(const k of G.keys()){
  let x=k/343|0; a.push((k%343/49|0)+1,(k%49/7|0)+1,k%7+1);sites.push(0,2*a[0],2*(a[0]+a[1]),2*(a[0]+a[1]+a[2]));
  walk(k,x);sites.length=0;a.length=0;
 }
 return {ncalls,max,total,wmax,ex,bank:[...bank].sort()};
}
const A=cap7anchors();
if(A.reduce((s,a)=>s+a.length,0)!==257834)throw Error("anchor census");
const flat=flat3();
if(flat.ncalls!==5168370||flat.max!==58||flat.wmax!==58||flat.bank.length!==2)throw Error("flat census");
const R=smart(A,3,50);
const totals=R.reduce((s,r)=>[s[0]+r.paths,s[1]+r.hit,s[2]+r.vis,s[3]+r.memo],[0,0,0,0]);
if(String(totals)!=="0,0,1814454,4986642")throw Error("wing census");
const primes=[];
for(let n=2;n<=2000;n++)if(primes.every(q=>n%q))primes.push(n);
for(let i=0;primes[i]<=101;i++)if(primes[i]>5){
 const a=primes.slice(i+1,i+102).map((x,j)=>(x-primes[i+j])/2);
 if(a.length!==101||a.every(x=>x<=7))throw Error("small starts");
}
console.log({flat,totals});
```
