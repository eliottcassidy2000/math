# Widths 128, 256 and 512: exact one-lie budgets for literal Lucas queries

The [width-64 adversarial game](https://github.com/eliottcassidy2000/math/blob/f767c3f87fa321989d84f27e35fbbc88f070a0a8/research/nemenyi-gilbreath-lucas-adaptive-one-lie-exact.md) gives exactly 12 adaptive queries. Here are the next three full widths:

| width | distinct tables | nonconstant literal cuts | minimum with one lie | minimum with one lie and one announced erasure |
|---:|---:|---:|---:|---:|
| 128 | 248 | 373 | **13** | **14** |
| 256 | 503 | 756 | **14** | **15** |
| 512 | 1,014 | 1,523 | **15** | **16** |

The ordinary one-lie transcript capacity permits 12, 13 and 14 respectively, but none is possible with literal queries. In each case the failed structural solve visits just four states, including the root. At the winning budgets, every actual table and every possible lie time (including no lie) is replayed: 3,472 cases at width 128, 7,545 at width 256, and 16,224 at width 512. These are exact local table-recovery results, not a claim about prime-gap readout.

## Exact faster search

Use [the Lucas representative theorem](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) to enumerate addresses below twice the enclosing dyadic width. At full widths, omit the high address a+P unless a has a highest zero bit H and a mod H is positive, by the pinned fiber characterization. Generate each full literal table by sliding a single bit register along the padded Lucas support, rather than reconstructing every syndrome window bit by bit. Reversal of bit order is immaterial; it gives a bijection on the literal words.

Order addresses by **bit reversal** before choosing one representative per table. By [the laminar membership theorem](https://github.com/eliottcassidy2000/math/blob/c71085cc6aaf2ab4dfe229ca0d62be8c78110305/research/lagrange-gilbreath-lucas-laminar-fixed-membership-bank.md), every literal yes-set is a dyadic class in raw address order, so is one interval in this order; deleting duplicate tables preserves intervals. The replay additionally checks contiguity for every generated literal question. Therefore one pair of prefix sums per adversarial state prices all candidate cuts without popcounting a mask for each one. Only surviving cuts need a bit-mask transition.

Maintain disjoint A (no lie spent) and B (one lie needed). For a yes cut S, the update is (A∩S, (B∩S)∪(A\S)); the no side is symmetric. With r queries left a branch must have transcript weight at most 2^r, assigning r+1 units to every candidate in A and one to every candidate in B. This is a necessary filter, not treated as sufficient. The recurrence tries every remaining distinct partition up to complement; a question constant on all surviving candidates has a truthful branch that changes nothing and does not help. Stored winning policies are checked by physical literal queries with a forced lie at every possible depth. Finally an additional announced erasure costs exactly one attempt: repeat it for the upper bound; the adversary erases the first query for the lower bound.

## Replay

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
  if(s===P && j>=P){const a=j-P;if(a===P-1)continue;
   const H=2**Math.floor(Math.log2((P-1)^a));if(a%H===0)continue;}
  const W=raw(s,j),key=s===P?String(j):[...W].sort((a,b)=>a<b?-1:a>b?1:0).join();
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
function game(code,rmax,limit=250000){
 const {V,U,Q}=code,n0=V.length;let calls=0;
 const memo=new Map(), policy=new Map(), key=(a,b,r)=>a+","+b+","+r; 
 function solve(A,B,r){
  if(++calls>limit)throw Error("limit");
  const k=key(A,B,r);if(memo.has(k))return memo.get(k);
  const pA=new Uint32Array(n0+1),pB=new Uint32Array(n0+1);
  for(let i=0,a=A,b=B;i<n0;i++,a>>=1n,b>>=1n){pA[i+1]=pA[i]+Number(a&1n);pB[i+1]=pB[i]+Number(b&1n);}
  const n=pA[n0],m=pB[n0];if(n+m<=1)return true;
  if(r===0||(r+1)*n+m>2**r)return false;
  const W=2**(r-1),pool=[],seen=new Set(),active=A|B;
  for(const q of Q){
   const x=pA[q.hi]-pA[q.lo],y=pB[q.hi]-pB[q.lo];
   const left=r*x+y+n-x,right=r*(n-x)+m-y+x;
   if(left>W||right>W)continue;
   const yes=q.mask&active,no=active^yes,id=yes<no?yes:no;
   if(!yes||!no||seen.has(id))continue;
   seen.add(id);pool.push([q,Math.max(left,right),left<right]);
  }
  pool.sort((a,b)=>a[1]-b[1]);
  for(const [q,rank,rev] of pool){
   const a=A&q.mask,b=B&q.mask,x=[a,b|(A^a),r-1],y=[A^a,(B^b)|a,r-1];
   if(rev?solve(...y)&&solve(...x):solve(...x)&&solve(...y)){
    memo.set(k,true);policy.set(k,q);return true;
   }
  }
  memo.set(k,false);return false;
 }
 function replay(){
  let cnt=0;
  for(let h=0;h<n0;h++)for(let lie=-1;lie<rmax;lie++){
   let a=U,b=0n,r=rmax,depth=0,mask=1n<<BigInt(h);
   while((a|b)&((a|b)-1n)){
    const q=policy.get(key(a,b,r));if(!q)throw Error("missing policy");
    let t=!!(q.mask&mask);if(depth===lie)t=!t;depth++;
    const d=t?q.mask:U^q.mask; b=(b&d)|(a&(U^d));a&=d;r--;
   }
   if((a|b)!==mask)throw Error("replay failed");cnt++;
  }
  return cnt;
 }
 const answer=solve(U,0n,rmax);return {answer,calls,n:n0,Q:Q.length,checked:answer?replay():0};
}
for(const [s,k,n,Q] of [[128,13,248,373],[256,14,503,756],[512,15,1014,1523]]){
 const d=tables(s),a=game(d,k-1),b=game(d,k);
 if(a.answer!==false||a.calls!==4||b.answer!==true||
    b.n!==n||b.Q!==Q||b.checked!==(k+1)*n)throw Error(JSON.stringify([a,b]));
 console.log({s,low:a,high:b});
}
```
