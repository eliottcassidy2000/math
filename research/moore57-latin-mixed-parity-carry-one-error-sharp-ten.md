# Ten adaptive mixed reads correct one lie in the six-bit Latin carrier

In the named full Latin carrier, the six orientation bits occur in three groups of two. A pair of bits from different groups can be queried either by its parity or by a carry (an AND of two specified literals). Each report is one bit. With at most one wrong report, the exact adaptive worst-case cost of this **mixed** family is **10**. That improves on [12 adaptive carry-only reads](https://github.com/eliottcassidy2000/math/blob/ef09a0ffb3e291084b4043466acac3a13ee8f489/research/moore57-six-bit-latin-adaptive-one-fault-eleven-to-twelve.md) and on the staged bank of [nine parity and three chosen absolute reads](https://github.com/eliottcassidy2000/math/blob/0459901ef2e477479b58ae770a4bf0c03df413a6/research/ramanujan_pair_literal_carry_exact_fixed_lower_bound.md). It matches the number of [fixed ternary ordinary counts](https://github.com/eliottcassidy2000/math/blob/aaefac28e740bbeebb1937a7fdd863a9a0be1da7/research/moore57-latin-ordinary-count-one-error-exact-ten.md), but with binary answers and feedback.

**Lower bound.** With q queries, for each of the 64 inputs the no-lie path and the q distinct paths with a lie at exactly one depth must all decode to that input. Pad early-stopping paths if needed. At q=9 this gives 64·10>2⁹, so depth nine is impossible even without restricting the binary question family.

**Upper bound.** The following self-contained exact decision-tree search finds a depth-ten strategy. A state (A,B) records assignments still possible with zero or one lies; applying a mask Q updates it exactly. The query bank is the 48 carry masks and 12 parity masks. The volume bound prunes a state only if its one-lie strings cannot fit. The replay separately tests the resulting strategy on all **704 assignment/fault-position combinations** (64 times the ten possible wrong depths plus no wrong answer). This is a finite certificate for the local readout, not an analytic existence claim for the 90-site layout.

```js
const pc = new Uint8Array(65536);
for (let i=1;i<65536;i++) pc[i]=pc[i>>1]+(i&1);
const count=x=>pc[Number(x&65535n)]+pc[Number((x>>16n)&65535n)]
             +pc[Number((x>>32n)&65535n)]+pc[Number(x>>48n)];
const F=(1n<<64n)-1n, qs=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1))
  for(let a=0;a<2;a++)for(let b=0;b<2;b++){
    let q=0n;
    for(let x=0;x<64;x++)if((x>>i&1)===a&&(x>>j&1)===b)q|=1n<<BigInt(x);
    qs.push(q);
  }
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1)){
  let q=0n;
  for(let x=0;x<64;x++)if(((x>>i)^(x>>j))&1)q|=1n<<BigInt(x);
  qs.push(q);
}
if(qs.length!==60)throw Error("query family");
const bad=Array.from({length:12},()=>new Set());
const good=Array.from({length:12},()=>new Map());
let visits=0;
function solve(A,B,d){
  if(count(A|B)<=1)return true;
  const n=count(A), nb=count(B);
  if(d===0||(d+1)*n+nb>(1<<d))return false;
  const k=A|(B<<64n);
  if(bad[d].has(k))return false;
  if(good[d].has(k))return true;
  visits++;
  const opts=[],seen=new Set(),lim=1<<(d-1);
  for(const q of qs){
    const u=A&q,v=B&q,na=count(u),p=count(v);
    const wy=d*na+p+n-na,wn=d*(n-na)+nb-p+na;
    if(wy>lim||wn>lim)continue;
    const a0=A^u,v0=B^v,k1=u|(v<<64n),k0=a0|(v0<<64n);
    if(seen.has(k1)||seen.has(k0))continue;
    seen.add(k1);
    if(!A&&((u|v)===(A|B)||(u|v)===0n))continue;
    opts.push([Math.max(wy,wn),Math.abs(2*na-n),wy,wn,u,v|a0,a0,v0|u,q]);
  }
  opts.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
  for(const [,,wy,wn,a,b,c,e,q] of opts)
    if(wy>=wn?solve(a,b,d-1)&&solve(c,e,d-1):solve(c,e,d-1)&&solve(a,b,d-1)){
      good[d].set(k,q);return true;
    }
  bad[d].add(k);return false;
}
if(!solve(F,0n,10)||visits!==543)throw Error("unexpected depth-10 census");
for(let x=0;x<64;x++)for(let lie=-1;lie<10;lie++){
  let A=F,B=0n;const target=1n<<BigInt(x);
  for(let d=10;count(A|B)>1;d--){
    if(d<=0)throw Error("depth");
    const Q=good[d].get(A|(B<<64n));
    if(Q===undefined)throw Error("missing strategy");
    const yes=!!(target&Q)!==(lie===10-d), W=yes?Q:F^Q;
    B=(B&W)|(A&(F^W));A&=W;
  }
  if((A|B)!==target)throw Error("wrong answer");
}


```
