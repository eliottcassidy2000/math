# The widened center cut is attained at every genuine width

**Theorem.** At every widening D=4^h, h≥0, and on either rail, the optimal additional-center count in the nonexceptional-prime grouped CRT model equals the rounded center cut
```
ceil((1872D−S−B)/4).
```
Here S is the read price at the 72D mandatory centers, B is the total premium in excess of four elsewhere, the length is 888D and the read distance is 192D. Hence the [exact cut formula and its exponent-periodic correction](https://github.com/eliottcassidy2000/math/blob/a4005e8330a3dee0d5b66ffa8643cfe12e1d2cbc/research/collatz-widened-center-price-exact-period-thirty.md) describe the integer optimum itself. In particular the correction from ceil(650831D/2002) is 30-periodic for h≥1, not just eventually periodic.

## Cover the entire orbit using bounded representatives

The [integer increment theorem](https://github.com/eliottcassidy2000/math/blob/a8c07512fb3666f4f1fae1fa090c74417aceab25/research/collatz-widened-center-cut-attained-by-integer-period-block.md) gives an optimal increment at T=9,513,504 on both rails. It appends 3,092,748,912 extra centers when width grows by T. The integer cut rises by exactly the same amount, and the full vector of center-type supplies grows by the stock used in that theorem. Thus any attained base width at least 4 lifts to its full progression. An increment is added in the inventory space: physical witnesses are chosen anew at the resulting width, not assumed to persist from the smaller board.

The powers of four modulo T consist of the transient residues 1,4,16 and a cycle of length 990 beginning at h=3. Use the least representative **at least four** of each residue in the tail h≥2, namely 16 followed by 990 cycle representatives. These representatives can be affine widths without themselves being powers of four. Each is no greater than the genuine width it represents. Apply the cut-optimal integer increment repeatedly. Width 1 is [already solved](https://github.com/eliottcassidy2000/math/blob/e2774493139cba2b0779dc82f902864239f55c9b/research/collatz-optimal-distance-192-bank-exact-325-new-centers.md), and width 4 is directly checked below.

## Integer witnesses for the orbit

The [mask-96 construction](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md) solves every representative. Take all mandatory and premium centers. Set the mask-9 quota to their stock by the six-mask exchange between [1,9,260] and [5,8,257]. This puts the read vector on the segment between the unshifted bank and its one-unit shift, both of which satisfy every cut at width one; the replay checks the endpoints and the interpolation region. Fill price-four shapes by their residual priced quotas, preferring the centers with more 96 stock, then more 530 stock. These two zero-price masks are checked along with all other physical products. The procedure produces an integral bank, not a feasibility statement about independent marginals.

The replay applies denominator inclusion–exclusion once symbolically for each rail. At the bounded representatives it evaluates only the resulting floor sums and the stock quotas. All finite calculations in the census fit exactly in the safe-integer range (in particular the largest product in the modular ceiling is bounded by T(T+4)). The repeat step uses the already verified integer block, so the replay never iterates up to a giant genuine width. No claim is made about a different fault model, minimum square radius or Collatz termination.

## Replay (Node.js)

```js

const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(x,y)=>(x%y+y)%y, ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;
const divs=n=>{let v=[];for(let d=1;d*d<=n;d++)if(n%d===0){v.push(d);if(d*d!==n)v.push(n/d);}return v};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s;};
const P=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i],n=j*a*242/b;if(!Number.isInteger(n))throw Error("phase");
 if(n===7502)throw Error("cap boundary");if(n>7502)continue;
 P.set(n,[...(P.get(n)??[]),i]);
}
const H=new Map(), W=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
for(const [n,L] of P)for(const d of divs(n)) H.set(d,[...(H.get(d)??[]),[n,L]]);
const Q=Z.reduce((u,[a])=>lcm(u,242n*BigInt(a)),1n);
const cmp=([a,b],[c,d])=>a<c?-1:a>c?1:b<d?-1:b>d?1:0;

const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const F=new Map(), base=Array(A.length).fill(0n);
const ep=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),x=h*BigInt(d-b);return [x,x+12n*BigInt(b)*h]});
const E=[...new Set(ep)].sort((a,b)=>a<b?-1:1);
for(let i=0;i+1<E.length;i++){
 const L=E[i],R=E[i+1], I=Z.reduce((s,_,j)=>s|((ep[2*j]<=L&&L<ep[2*j+1])?1<<j:0),0);
 for(const [d,rows] of H){
  const v=A.map(()=>0);let seed=false;
  for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(I&(1<<j)),0);if(!a)continue;if(!A.includes(a))throw Error("new mask "+a);v[A.indexOf(a)]++;seed||=n===4752&&a===584;}
  if(v.every(x=>!x))continue;
  const phi=divs(d).reduce((s,e)=>s+mu(d/e)*e,0),c=(R-L)*BigInt(phi);
  if(seed){v.forEach((x,j)=>base[j]+=BigInt(x)*c);continue;}
  const k=v.join();F.set(k,(F.get(k)??0n)+c);
 }
}
const cost=v=>v.reduce((s,x,j)=>s+x*(W.get(A[j])??0),0), opts=[];
const pos=base.slice();
for(const [k,n] of F){const v=k.split(',').map(Number),w=cost(v);
 if(w>4)v.forEach((x,j)=>pos[j]+=BigInt(x)*n);
 if(w===4)opts.push([v,n]);
}
const dot=(a,b)=>{let x=a&b,t=0;for(;x;x&=x-1)t^=1;return t};
const priced=v=>v.flatMap((x,j)=>W.has(A[j])&&x?[[A[j],x]]:[]).join(':');
const y=X.map((x,j)=>x+([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
for(const z of [X,y]){
 if(z.reduce((a,b)=>a+b)!==888||z[A.indexOf(584)]!==72||z.some(v=>v<0))throw Error('base vector');
 for(let i=1;i<1024;i++)if(z.reduce((s,x,j)=>s+dot(A[j],i)*x,0)<192)throw Error('distance');
}
const T=Number(Q);
const stockTemplate=(neg)=>{
 const s=neg?-1n:1n,M=neg?1536n*242n*2000n-373421865n-12n:373421865n,r=M%242n;
 const ep=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),u=h*(r*BigInt(a)+BigInt(neg?12*(a-b)-d:d)-s*BigInt(b)),v=h*s*BigInt(b);return [[u,v],[u+12n*BigInt(b)*h,v]]});
 const E=[...new Map(ep.map(x=>[x.join(),x])).values()].sort(cmp),toId=new Map(E.map((p,i)=>[p.join(),i]));
 if(E.some((p,i)=>i&&4n*p[0]+p[1]<4n*E[i-1][0]+E[i-1][1]))throw Error('unstable');
 const atoms=new Map(),types=[],idx=new Map(),work=[];
 function atom(i,e){
  const key=[i,e].join();if(!atoms.has(key)){
   const [x,y]=E[i].map(n=>BigInt(e)*n),a=mod(x,Q),b=mod(y,Q);
   atoms.set(key,[atoms.size,Number((x-a)/Q),Number((y-b)/Q),Number(a),Number(b)]);
  }
  return atoms.get(key)[0];
 }
 for(let i=0;i+1<E.length;i++){
  const m=Z.reduce((s,_,j)=>s|((toId.get(ep[2*j].join())<=i&&i<toId.get(ep[2*j+1].join()))?1<<j:0),0);
  for(const [d,rows] of H){
   const v=A.map(()=>0);let seed=false;
   for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(m&(1<<j)),0);if(!a)continue;const k=A.indexOf(a);if(k<0)throw Error('unexpected mask');v[k]++;seed||=n===4752&&a===584;}
   if(v.every(x=>!x))continue;
   const key=[Number(seed),...v].join();
   if(!idx.has(key)){idx.set(key,types.length);types.push({v,seed,p:cost(v),shape:priced(v)})}
   const id=idx.get(key);
   for(const e of divs(d)){let u=mu(d/e);if(u)work.push([id,atom(i,e),atom(i+1,e),u]);}
  }
 }
 const med=types.map((t,i)=>i).filter(i=>!types[i].seed&&types[i].p===4).sort((a,b)=>types[b].v[A.indexOf(96)]-types[a].v[A.indexOf(96)]||types[b].v[A.indexOf(530)]-types[a].v[A.indexOf(530)]);
 return D=>{
  if(!Number.isSafeInteger(D)||D<4||D>T+3)throw Error('representative');
  const val=[...atoms.values()].map(([i,l,c,a,b])=>{
   const y=a*D+b;if(!Number.isSafeInteger(y))throw Error('unsafe');
   const rem=y%T;return l*D+c+(y-rem)/T+Number(rem>0);
  });
  const N=types.map(()=>0);
  for(const [id,l,r,u] of work){N[id]+=u*(val[r]-val[l]);if(!Number.isSafeInteger(N[id]))throw Error('unsafe stock sum');}
  let S=0,B=0,chosen=0;const cap=A.map(()=>0),seed=A.indexOf(584);
  for(let i=0;i<N.length;i++){
   const n=N[i],t=types[i];if(n<0)throw Error('stock');
   if(t.seed){S+=t.p*n;t.v.forEach((x,j)=>cap[j]+=x*n);}
   else if(t.p>4){B+=(t.p-4)*n;chosen+=n;t.v.forEach((x,j)=>cap[j]+=x*n);}
  }
  if(cap[seed]!==72*D)throw Error('forced stock');
  const delta=34*D-cap[A.indexOf(9)];
  const tgt=X.map((x,j)=>x*D+delta*([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
  if(delta<0||delta>D)throw Error('distance region');
  const need=a=>tgt[A.indexOf(a)]-cap[A.indexOf(a)],req=new Map();
  for(const a of [48,72,3,5,386,208])req.set(a+',1',need(a));
  req.set('36,1:260,1',need(260));req.set('36,2',Math.ceil((need(36)-need(260))/2));req.set('768,2',Math.ceil(need(768)/2));
  for(const i of med){
   const {v,shape}=types[i],q=req.get(shape),n=N[i];
   if(q===undefined||q<0)throw Error('shape');const m=Math.min(q,n);chosen+=m;req.set(shape,q-m);
   for(let j=0;j<A.length;j++)cap[j]+=m*v[j];
  }
  if([...req.values()].some(Boolean))throw Error('missing priced shape');
  return {D,neg,delta,chosen,lower:Math.ceil((1872*D-S-B)/4),miss:A.map((a,j)=>[a,tgt[j]-cap[j]]).filter(([a,d])=>d>0)};
 };
};
const plus=stockTemplate(false),minus=stockTemplate(true);

function check(D){
 for(const bank of [plus,minus]){
  const v=bank(D);if(v.chosen!==v.lower||v.miss.length)throw Error(JSON.stringify(v));
 }
}
check(4);
let r=16,h=2;
const seen=new Map();
while(!seen.has(r)){
 seen.set(r,h++);
 const D=r<4?r+T:r;
 check(D);
 r=4*r%T;
}
if(seen.size!==991||seen.get(r)!==3||h!==993)throw Error('orbit');
console.log('Verified both rails at all 991 tail representatives, and at width four.');
```
