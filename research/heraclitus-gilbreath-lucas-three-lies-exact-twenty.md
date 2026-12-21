# Three lies at width 64 take exactly twenty adaptive Lucas queries

[Riemann's width-64 bracket](https://github.com/eliottcassidy2000/math/blob/d11684247fcf32df36205b122954dea89c1a5f99/research/riemann-gilbreath-lucas-three-lie-adaptive-bracket.md) left cost 19 or 20 for three silently wrong literal charge-one queries with fresh rereads. The exact cost is **20**. With an additional announced erasure it is **21**: the adversary can erase the first query for the lower bound, and rerunning it suffices for the upper bound. The known fixed cost is 657, not changed here.

## Interval prices, exact search, and independent replay

There are 121 distinct local tables and 182 distinct nonconstant literal questions. As in the [one-lie interval solver](https://github.com/eliottcassidy2000/math/blob/4c85e554b9dd5584158396c827787c3842f3ffd0/research/heraclitus-gilbreath-lucas-128-256-one-lie-interval-decoder.md), zero-padded Lucas supports generate the literal words exactly, and bit-reversing the address order makes every question an interval. A separate prefix-count array for each number of spent lies prices every candidate cut. This avoids a population count on each of four large bitsets for each trial query.

For r replies remaining and a candidate in bucket i, its truthful-membership successor has weight W_(r−1)(i), and its other successor has weight W_(r−1)(i+1), where W_r(i)=Σ_(0≤j≤3−i) binom(r,j). Use the weights only to reject branches whose available transcripts cannot hold all candidates. Otherwise solve every legal partition (up to swapping the yes/no children) with the exact spent-lie update. A uniform question cannot improve a worst-case budget because the matching reply leaves the same live state.

At depth 19 the replay rules out all cuts after **265,029 nontrivial states** (683,461 total calls). At depth 20 it finds a strategy after 5,924 nontrivial states. A second pass fixes each true table and traverses every available truthful and false reply up to three lies, including early leaves; all **72,690** legal adaptive transcripts identify the right table. These numbers reproduce the depth-18 and depth-20 nontrivial state benchmarks up to the elimination of a redundant uniform trial. This is a lookup theorem; it does not claim fault tolerance for real prime inputs or a wider wall certificate.

## Executable replay

```js
function raw(s,j){
 const mask=(1n<<BigInt(s))-1n,T=new Set();let r=0n;
 for(let u=0;u<j+s;u++){r=((r<<1n)|BigInt(u<=j&&(u&j)===u))&mask;if(r)T.add(r);}
 return T;
}
function tables(s){
 const P=2**Math.ceil(Math.log2(s)),L=P*2,tab=new Map();
 for(let t=0;t<L;t++){
  let j=0;for(let v=t,k=L;k>1;k>>=1,v>>=1)j=2*j+(v&1);
  const W=raw(s,j),key=[...W].sort((a,b)=>a<b?-1:a>b?1:0).join();
  if(!tab.has(key))tab.set(key,[j,W]);
 }
 const V=[...tab.values()],all=new Map();
 for(let i=0;i<V.length;i++)for(const w of V[i][1]){
   if(!all.has(w))all.set(w,[]);all.get(w).push(i);
 }
 const Q=new Map(),U=(1n<<BigInt(V.length))-1n;
 for(const [word,R] of all){const lo=R[0],hi=R.at(-1)+1;
  if(hi-lo!==R.length)throw Error("not interval");
  if(lo!==0||hi!==V.length)Q.set(lo+","+hi,{lo,hi,word,mask:((1n<<BigInt(hi))-(1n<<BigInt(lo)))});
 }
 return {V,U,Q:[...Q.values()]};
}
function multi(d,e,t,lim){
 const {V,U,Q}=d,n=V.length;
 const bin=(r,k)=>{let c=1,v=1;for(let i=1;i<=Math.min(k,r);i++){c=c*(r-i+1)/i;v+=c;}return v;};
 const W=Array.from({length:t+1},(_,r)=>Array.from({length:e+1},(_,j)=>bin(r,e-j)));
 const R=Array.from({length:t+1},(_,r)=>Array.from({length:e+1},(_,j)=>W[r][j]-(W[r][j+1]||0)));
 const seen=new Map(),policy=new Map();let visits=0,activeVisits=0;
 function solve(A,r){
  if(++visits>lim)throw Error("limit");
  let all=A.reduce((x,y)=>x|y,0n);if(!(all&(all-1n)))return true;
  if(r===0)return false;const key=r+":"+A.join();if(seen.has(key))return seen.get(key);
  let P=[],total=0;
  for(let j=0;j<=e;j++){let p=new Uint32Array(n+1),a=A[j];for(let i=0;i<n;i++,a>>=1n)p[i+1]=p[i]+Number(a&1n);P.push(p);total+=p[n]*W[r][j];}
  if(total>2**r)return false;
  activeVisits++;const pool=[],used=new Set(),cut=2**(r-1);let baseline=0;
  for(let j=0;j<e;j++)baseline+=P[j][n]*W[r-1][j+1];
  for(const q of Q){
   let c=baseline;for(let j=0;j<=e;j++)c+=(P[j][q.hi]-P[j][q.lo])*R[r-1][j];
   if(c>cut||total-c>cut)continue;
   const yes=q.mask&all,no=yes^all,id=yes<no?yes:no;
   if(!yes||!no||used.has(id))continue;used.add(id);
   pool.push([Math.max(c,total-c),q,c>=total-c]);
  }
  pool.sort((x,y)=>x[0]-y[0]);
  for(const [_,q,left] of pool){
   const yes=q.mask,no=U^yes;
   const push=(X,Y)=>A.map((a,j)=>(a&X)|((A[j-1]||0n)&Y));
   const a=push(yes,no),b=push(no,yes);
   if(left?solve(a,r-1)&&solve(b,r-1):solve(b,r-1)&&solve(a,r-1)){
    seen.set(key,true);policy.set(key,q);return true;}
  }
  seen.set(key,false);return false;
 }
 let ans;try{ans=solve([U,...Array(e).fill(0n)],t);}catch(e){return{error:String(e),visits,activeVisits,seen:seen.size};}
 if(!ans)return {ans,visits,activeVisits};
 let checks=0;
 function replay(h,A,r,k){
   const z=A.reduce((a,b)=>a|b,0n);
   if(!(z&(z-1n))){if(z!==h)throw Error("replay");checks++;return;}
   const q=policy.get(r+":"+A.join());if(!q||!r)throw Error("strategy");
   const yes=q.mask,no=U^yes,x=h&yes,y=x?yes:no,d=x?no:yes;
   const push=(X,Y)=>A.map((a,j)=>(a&X)|((A[j-1]||0n)&Y));
   replay(h,push(y,d),r-1,k);if(k)replay(h,push(d,y),r-1,k-1);
 }
 for(let i=0;i<n;i++)replay(1n<<BigInt(i),[U,...Array(e).fill(0n)],t,e);
 return{ans,visits,activeVisits,checks};
}
const d=tables(64);
if(d.V.length!==121||d.Q.length!==182)throw Error("literal catalog");
const a=multi(d,19,3500000),b=multi(d,20,3500000);
if(a.ans!==false||a.activeVisits!==265029||b.ans!==true||b.checks!==72690)
 throw Error(JSON.stringify({a,b}));
console.log(a,b);
```
