# A surviving gap-fourteen 2 has an even row 70 and an eight-bit lag phase

For 99 or more consecutive prime gaps at most 14, starting at a prime above 5, if the normalized apex is 2 at depth \(T\ge98\), then its ancestor interval in **row 70 is entirely in {0,2}**. Its last ancestor row containing a value above 2 is an odd {1,3} row \(j\) with \(3\le j\le69\). The value of \(j\) is uniquely determined by the prime residues mod 4. This narrows the remaining search, not the current [unconditional binary depth-217 bound](https://github.com/eliottcassidy2000/math/commit/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce) by itself.

## Finite filters

Use the [sharp height-three depth-83 entry](https://github.com/eliottcassidy2000/math/commit/bffc418a6286735fae73fb61c67bb051b70d2a9f) and the maximum-ancestor theorem. Consider depth 98 first. If there is no row \(j\ge3\) containing a value above 2, the whole row-3 interval is {0,2}. Its rolling three-gap graph, with the wheel through 13 and additional monotone masks at 17,19,23,29,31, gives zero 99-gap paths in 5,445,573 prefix visits.

Otherwise the row immediately after the last-high row \(j\) is entirely {0,2}. The row \(j\) has common parity and maximum at most four. If even, it is in {0,2,4} with adjacent entries differing by at most 2, and the first 4 is an anchor. For \(4\le j\le32\), wheel length bounds alone give raw apex depth at most 97. For \(33\le j\le50\) enumeration through the five extra prime masks gives raw depth at most 60 (the enumeration may stop at depth 110, but never reaches it). For \(j=3\), lifting anchors through 17 brings the raw bound down to 86, again without terminal parity. The length state now retains the previous row value as well as the outgoing difference vector, since neighboring values 0 and 4 are incompatible.

If odd, row \(j\) is {1,3} and its first 3 is an anchor. To test \(70\le j\le82\), build the complete high-three bank using the earlier last-4 join. The flat {0,3} construction cannot reach 70. If the last-4 join reaches 70 or later, it must have an admissible 71-gap subpath containing its first-4 anchor. This reduces the inner join to 22 levels. The resulting anchor counts from depths 70 through 82 are 9342, 7568, 9240, 5928, 5338, 3540, 3330, 710, 388, 366, 240, 192, 72. Each is counted with its through-13 wheel residue. Replay the two outer wings with the same residue masks and exact Pascal read for \(1+2b\). At depth 98, there are 72 paths through the five masks when \(j=70\) and none at any higher \(j\). All 72 Pascal bits cancel. This strengthens the [row-80 branch restriction](https://github.com/eliottcassidy2000/math/commit/87bbf081a098adfc640d04368e0b91db04f20636) at depths at least 98, not its result at depth 93.

These prime masks are necessary for actual starts above 83. Direct enumeration finds no qualifying 99-gap window for smaller odd prime starts above 5. For \(T>98\), the same restrictions apply: if the last-high row is no later than 98, the outer row-98 ancestors of the 2 are {0,2} and include a 2. In a depth-98 subcone with apex 2, the last-high row is the same \(j\); if that subcone omitted all marked 3s or 4s from row \(j\), its next row would be zero in the odd case or might still contain 2 in the even case. In the latter event it is covered by the no-high branch or by a smaller last-high row. Alternatively, the even and no-high length bounds exclude the corresponding 99-gap subpaths directly, retaining the first 4 for the even case. In the odd case a subcone with no row-\(j\) 3 would be constant 1 at that row and could not give a 2. The global last-high row never exceeds 82, so the restriction is exhaustive.

## Read the remaining row directly from the prime residue word

Set \(u_i=(p_i-1)/2\bmod2\), \(\Delta=1+S\) over \(\mathbf F_2\), and let \(d\) be the degree of the finite Newton expansion \(u_i=\sum_{r\ge0}c_r\binom{i}{r}\), where \(c_r=(\Delta^r u)_0\). The coefficients are unique by unitriangularity. If row \(j\) is {1,3} throughout, \(\Delta^{j+1}u=1\) and the next read is zero. Thus **\(d=j+1\)**, and at depth \(T\ge98\) only \(4\le d\le70\) can survive. This is a modular necessary condition, not sufficient for a height-two integer apex. For a word of 100 prime-site bits, it leaves at most \(2^{71}\) out of \(2^{100}\) abstract phases; no uniform-prime assertion is involved.

The stronger point here is the short two-lane state. Write
\[
w_i=u_i+u_{i+64}=\Delta^{64}u_i.
\]
Then \(\Delta^7w=0\), so \(w_{i+8}=w_i\), and every eight consecutive phase bits have XOR zero. A two-walk comparison at lag 64 can therefore keep **only the initial even-XOR eight-bit mask**, instead of free parity differences at every position. This is not the exact unsigned constraint, but it retains more information than just forcing equality at lag 128. It gives a concrete next comparison to test against the wheel.

## Replay of the finite filters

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

function odd(A,start,end,T=100){
 const P=[3,5,7,11,13],N=15015,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0,max=0;const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,fn){
    for(let g=1;g<=7;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if(z===1||(dir===1&&z===3))fn(y,ep,g,z);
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
        max=Math.max(max,j+L+R);if(L+R===h){paths++;hit+=par;return;}
        moves(y,e,1,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===3?opts[L+R+1]:0));});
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
function long3(A,J,lo=70,hi=82){
 const P=[3,5,7,11,13],W=15015,U=new Uint8Array(W),Q=[17,19,23,29,31],extra=[37,41,43,47,53,59,61,67,71,73,79,83],full=Q.map(p=>2**p-1);
 for(let i=0;i<W;i++)U[i]=+P.every(p=>i%p);const B=Array.from({length:hi+1},()=>new Map()),record=[];
 for(const j of J){
  let visits=0;
  function step(mask,n){const r=[];for(let t=0;t<Q.length;t++){const p=Q[t],k=mask[t]|1<<((n%p+p)%p);if(k===full[t])return null;r.push(k);}return r;}
  function moves(x,e,d,f){for(let g=1;g<=7;g++){const y=(x+2*g*d+W)%W;if(!U[y])continue;const ep=[g];for(let i=0;i<j-1;i++)ep.push(Math.abs(ep[i]-e[i]));const z=Math.abs(ep[j-1]-e[j-1]);if(z===1||d===1&&z===4)f(y,ep,g,z);}}
  const ML=new Map(),MR=new Map();
  function len(x,e,d){const M=d===1?MR:ML,k=x+":"+e.join("");if(M.has(k))return M.get(k);let n=0;moves(x,e,d,(y,ep)=>n=Math.max(n,1+len(y,ep,d)));M.set(k,n);return n;}
  for(const {x,w} of A[j]){
   const sites=[0];for(const g of w)sites.push(sites.at(-1)+2*g);const end=sites.at(-1),rx=(x+end)%W,re=edge(w.slice(-j)),le=edge(w.slice(0,j).reverse()),rm=j<=32?len(rx,re,1):hi-j;
   const init=Q.map(p=>sites.reduce((m,x)=>m|1<<(x%p),0)),L=[],R=[],bits=[];
   function left(y,e,s,m){
    if(j<=32&&j+L.length+len(y,e,-1)+rm<lo)return;
    function right(y,e,k,m){
     const h=L.length+R.length,n=j+h;if(j<=32&&n+len(y,e,1)<lo)return;
     if(++visits>12000000)throw Error("limit "+j);
     if(n>=lo){
      let b=0;for(let t=h;;t=(t-1)&h){b^=t===L.length?1:(t>L.length?bits[t-L.length-1]:0);if(!t)break;}
      if(b){const a=[...L].reverse().concat(w,R),ss=[0];for(const g of a)ss.push(ss.at(-1)+2*g);if(!extra.some(p=>p<=ss.length&&new Set(ss.map(v=>v%p)).size===p)){const x0=(x+s+W)%W;B[n].set(x0+":"+a.join(""),{x:x0,w:a});}}
     }
     if(n<hi)moves(y,e,1,(y,ep,g,z)=>{const p=k+2*g,b=step(m,p);if(!b)return;R.push(g);bits.push(+(z===4));right(y,ep,p,b);bits.pop();R.pop();});
    }
    if(j+L.length+rm>=lo)right(rx,re,end,m);
    if(j+L.length<hi)moves(y,e,-1,(y,ep,g)=>{const k=s-2*g,b=step(m,k);if(!b)return;L.push(g);left(y,ep,k,b);L.pop();});
   }
   left(x,le,0,init);
  }
  record.push([j,visits]);
 }
 return {B:B.map(m=>[...m.values()]),record};
}
function even(A,start,end,T=100){
 const P=[3,5,7,11,13],N=15015,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0,max=0;const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,prev,fn){
    for(let g=1;g<=7;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if((z===0||z===2||dir===1&&z===4)&&Math.abs(z-prev)<=2)fn(y,ep,g,z);
    }
   }
   function len(x,e,d,prev){
     const M=d===1?memoR:memoL,k=x+":"+prev+":"+e.join("");if(M.has(k))return M.get(k);let b=0;
     moves(x,e,d,prev,(y,ep,_g,z)=>b=Math.max(b,1+len(y,ep,d,z)));M.set(k,b);return b;
   }
   for(const {x,w} of A[j]){
    const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
    const init=Q.map(p=>s.reduce((a,b)=>a|(1<<(b%p)),0));
    const re=edge(w.slice(-j)),le=edge(w.slice(0,j).reverse());
    const n=s.at(-1),rx=(x+n)%N;
    const rm=j<=32?len(rx,re,1,4):h;if(j<=32)max=Math.max(max,j+rm+len(x,le,-1,4));
    function left(y,e,k,m,L,z0=4){
      if(j<=32&&L+len(y,e,-1,z0)+rm<h)return;
      if(++vis>8000000)throw Error("limit "+j);
      function right(y,e,k,m,R,par,z0=4){
        if(j<=32&&L+R+len(y,e,1,z0)<h)return;
        if(++vis>8000000)throw Error("limit "+j);
        if(j>32)max=Math.max(max,j+L+R);if(L+R===h){paths++;hit+=par;return;}
        moves(y,e,1,z0,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===2?opts[L+R+1]:0),v);});
      }
      if(L+rm>=h)right(rx,re,n,m,0,0);
      if(L<h)moves(y,e,-1,z0,(z,f,g,v)=>{const p=k-2*g,b=step(m,p);if(b)left(z,f,p,b,L+1,v);});
    }
    left(x,le,0,init,0);
   }
   out.push({j,paths,hit,vis,max,memo:memoL.size+memoR.size});
 }
 return out;
}
function evenLift(A,start,end,T=100){
 const P=[3,5,7,11,13,17],N=255255,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0,max=0;const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,prev,fn){
    for(let g=1;g<=7;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if((z===0||z===2||dir===1&&z===4)&&Math.abs(z-prev)<=2)fn(y,ep,g,z);
    }
   }
   function len(x,e,d,prev){
     const M=d===1?memoR:memoL,k=x+":"+prev+":"+e.join("");if(M.has(k))return M.get(k);let b=0;
     moves(x,e,d,prev,(y,ep,_g,z)=>b=Math.max(b,1+len(y,ep,d,z)));M.set(k,b);return b;
   }
   for(const {x:x0,w} of A[j])for(let x=x0;x<N;x+=15015){
    const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
    if(s.some(o=>!U[(x+o)%N]))continue;const init=Q.map(p=>s.reduce((a,b)=>a|(1<<(b%p)),0));
    const re=edge(w.slice(-j)),le=edge(w.slice(0,j).reverse());
    const n=s.at(-1),rx=(x+n)%N;
    const rm=j<=32?len(rx,re,1,4):h;max=Math.max(max,j+rm+len(x,le,-1,4));
    function left(y,e,k,m,L,z0=4){
      if(j<=32&&L+len(y,e,-1,z0)+rm<h)return;
      if(++vis>8000000)throw Error("limit "+j);
      function right(y,e,k,m,R,par,z0=4){
        if(j<=32&&L+R+len(y,e,1,z0)<h)return;
        if(++vis>8000000)throw Error("limit "+j);
        if(L+R===h){paths++;hit+=par;return;}
        moves(y,e,1,z0,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===2?opts[L+R+1]:0),v);});
      }
      if(L+rm>=h)right(rx,re,n,m,0,0);
      if(L<h)moves(y,e,-1,z0,(z,f,g,v)=>{const p=k-2*g,b=step(m,p);if(b)left(z,f,p,b,L+1,v);});
    }
    left(x,le,0,init,0);
   }
   out.push({j,paths,hit,vis,max,memo:memoL.size+memoR.size});
 }
 return out;
}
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
function flatTarget(T){
 const P=[3,5,7,11,13],W=15015,V=new Uint8Array(W),G=new Map(),key=(x,a,b,c)=>x*343+(a-1)*49+(b-1)*7+c-1;
 for(let i=0;i<W;i++)V[i]=+P.every(p=>i%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=7;a++){const y=(x+2*a)%W;if(!V[y])continue;for(let b=1;b<=7;b++){const z=(y+2*b)%W;if(!V[z])continue;for(let c=1;c<=7;c++){const t=(z+2*c)%W;if(!V[t])continue;const e=[];for(let d=1;d<=7;d++){if(!V[(t+2*d)%W])continue;const e1=Math.abs(a-b),e2=Math.abs(b-c),e3=Math.abs(c-d),k=Math.abs(Math.abs(e1-e2)-Math.abs(e2-e3));if(k===0||k===2)e.push([key(y,b,c,d),d,+(k===2)]);}G.set(key(x,a,b,c),e)}}}


 const Q=[17,19,23,29,31],full=Q.map(p=>2**p-1),M=new Map();let visits=0,hits=0,parHits=0,raw=null;
 function len(k){if(M.has(k))return M.get(k);let n=0;for(const [v] of G.get(k))n=Math.max(n,1+len(v));M.set(k,n);return n;}
 const H=T-3;
 function walk(k,w,o,n,m,bit){
   visits++;
   if(n===H+1){hits++;parHits+=bit;if(bit)raw??=w.join("");return;}
   for(const [v,g,b] of G.get(k)){
    if(len(v)<H-n)continue;
    const s=o+2*g,B=[];let ok=true;
    for(let i=0;i<Q.length;i++){const p=Q[i],f=m[i]|1<<(s%p);if(f===full[i]){ok=false;break;}B.push(f);}if(!ok)continue;
    w.push(g);walk(v,w,s,n+1,B,bit^(b&&((n&H)===n)?1:0));w.pop();
   }
 }
 for(const k of G.keys())if(len(k)>=H+1){
  const w=[(k%343/49|0)+1,(k%49/7|0)+1,k%7+1],s=w.reduce((a,b)=>a+2*b,0);
  const p=[0,2*w[0],2*(w[0]+w[1]),s],m=Q.map(q=>p.reduce((a,b)=>a|1<<(b%q),0));walk(k,w,s,0,m,0);
 }
 return {T,visits,hits,parHits,raw};
}
const A=cap7anchors(),F=flatTarget(98);
if(F.hits!==0||F.visits!==5445573)throw Error("flat branch");
const E=even(A,4,50,110),[S]=evenLift(A,3,3,110);
if(E.some(r=>r.paths)||Math.max(...E.filter(r=>r.j<=32).map(r=>r.max))!==97||
   Math.max(...E.filter(r=>r.j>=33).map(r=>r.max))!==60||S.max!==86||S.paths)
 throw Error("even branch");
const J=smart(A,3,50,70).filter(r=>r.paths).map(r=>r.j);
if(String(J)!=="5,7,9,11,12,13,14,15,16,17,19,20,21,22,23,24,25,26,32,33,35,36")throw Error("height-three inner levels");
const {B}=long3(A,J),N=B.slice(70).map(x=>x.length);
if(String(N)!=="9342,7568,9240,5928,5338,3540,3330,710,388,366,240,192,72")throw Error("upper odd bank");
const R=odd(B,70,82,98);
if(R[0].paths!==72||R.some(r=>r.hit)||R.slice(1).some(r=>r.paths))throw Error("upper odd branch");
const p=[];for(let n=2;n<=2000;n++)if(p.every(q=>n%q))p.push(n);
for(let i=0;p[i]<=83;i++)if(p[i]>5){
 const w=p.slice(i+1,i+100).map((x,j)=>(x-p[i+j])/2);
 if(w.length!==99||w.every(g=>g<=7))throw Error("small start");
}
console.log({F,evenLift:S,J,N,R});
```
