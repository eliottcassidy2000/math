# A three-for-two exchange reduces the fixed 24-phase Rule 30 bank

Starting from the [357-row bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796977182120619) on the [same three left-rotation schedules](https://github.com/eliottcassidy2000/math/commit/0dfe05ad9a143ecf636c808d132a0d70dceb5e12), there is no single deletion and no two-for-one exchange, but a **three-for-two exchange** works. The resulting bank has **356 rows**, split as 117,110,129. It makes the 24 late reads pairwise uniform on the same independent starting rows, not jointly uniform.

In the convention \(j\mapsto18^j\) in Nim multiplication, with schedule numbers starting at 1:

- Remove exponents 82 and 217 from schedule 1, and exponent 226 from schedule 3.
- Add exponent 248 to schedule 1 and exponent 86 to schedule 2.

The three resulting selector masks (bit j retains the row of exponent j) are

```text
dc4501d64545d45d05b6860afe8e0baea27be822722801d55165d4d57395d44
1323357fc900d68027f49202f8145ef28134036919da4144bc4b7b32825ca8a8
71a49401e7af9fcf88186c6f17fb610090c05cefc26476ab15b5021ed8f3fe7c
```

A [later 350-row periodic construction](https://github.com/eliottcassidy2000/math/commit/c5c29b018a40c36c8d0ceaad5c90c017ccef0930) improves the global upper bound for these schedules. The present result is an exact example of a successful three-for-two move from a bank rigid against smaller moves.

## Why the bounded exchange test is exact

For every time pair, normalize the second nonzero Walsh mask to 1 and form the three sets of killing exponents, one per schedule. Common scalar multiplication accounts for the other 254 shifts. Include one marginal axis per time; the single-time law is unchanged by spatial rotation. This gives 70,680 normalized patterns. For a shift s, the actual killer set is the simultaneous cyclic shift of those three 255-bit masks. Independent rows multiply Walsh coefficients, so every shifted killer set needs a selected row.

For an exchange dropping at most three rows, the only constraints that could break are those with at most three currently selected killers. For each pattern, accumulate the shifts hit once, twice, three times and four times by bitwise OR, proceeding from the fourth threshold to the first when including a new row. Read out individual constraints only below the fourth threshold, and deduplicate equal killer sets. The starting bank has exactly 2,109 distinct one-hit, 6,500 two-hit and 14,785 three-hit constraints.

For two-for-one, intersect the possible replacement sets of every singleton constraint on either removed row and every double constraint on those two rows. None has an inactive replacement. For three-for-two, fix a pair of inactive additions and first discard any prospective deletion that would leave one of its singleton constraints uncovered. Search triples among the survivors, testing every affected two-hit and three-hit constraint. This produces the exchange above. A fresh at-least-one test of **every** normalized pattern and all its shifts verifies the new bank. The local certificate is not a lower bound of 356 for arbitrary banks.

## Exact replay (JavaScript)

```js
const AH=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const PH=[
 [0,7,5,2,0,5,7,2,4,7,7,6,2,1,7,0,2,3,2,4,6,5,1,0],
 [0,5,0,0,4,4,4,2,3,3,1,3,2,5,5,5,7,5,5,6,6,6,0,6],
 [0,2,3,3,5,1,6,3,1,7,6,3,5,1,6,6,5,6,4,0,0,2,2,0]
];
const p=new Uint8Array(256);
for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let v=0;for(let i=0;i<8;i++)v|=p[mul(w,1<<i)&a]<<i;return v;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){
 x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);
 return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;
}
const A=[];let f=Array.from({length:256},(_,x)=>x);
for(let h=0;h<=55;h++){
 const z=new Uint32Array(256*8);
 for(let a=0;a<256;a++)for(let x=0;x<256;x++)z[8*a+(x>>5)]|=p[a&f[x]]<<(x&31);
 A[h]=z;f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}

const hx=["cc4501d66545d45d05b6860afe8e0baea27be822726801d55165d4d57395d44","1323357fc900d68027f49202f8145ef281340369199a4144bc4b7b32825ca8a8","71a49405e7af9fcf88186c6f17fb610090c05cefc26476ab15b5021ed8f3fe7c"];
const N=255,G=(1n<<255n)-1n, H=(1n<<765n)-1n;
let mask=hx.map(x=>BigInt("0x"+x)).reduce((x,y,i)=>x|(y<<BigInt(255*i)),0n);
const pow=[];for(let x=1;!pow.includes(x);x=mul(x,18))pow.push(x);
const D=pow.map(w=>T[w]);
const bin=Array.from({length:765},(_,i)=>1n<<BigInt(i));
const low=Array.from({length:255},(_,i)=>(1n<<BigInt(i))-1n);
const rt=(x,i)=>(x>>BigInt(i))|((x&low[i])<<BigInt(255-i));
const rows=m=>bin.flatMap((b,i)=>m&b?[i]:[]);
const ks=[], bts=[];
function make(pattern,W){
 let K=0n;for(let i=0;i<255;i++){
  if(W(D[i]))K|=bin[i];
 }
 return K;
}
for(let i=0;i<AH.length;i++){
 const X=A[AH[i]];
 const m=make(0,L=>{let e=L[1]*8,z=0;for(let l=0;l<8;l++)z+=pop(X[e+l]);return z===128;});
 ks.push([m,m,m]);
 for(let j=i+1;j<AH.length;j++){
  const Y=A[AH[j]], R=PH.map(Q=>(Q[j]-Q[i])&7);
  for(let a=0;a<256;a++){
   const K=R.map(r=>make(a,L=>{const x=L[a]*8,y=rot(L[1],r)*8;let z=0;
    for(let l=0;l<8;l++)z+=pop(X[x+l]^Y[y+l]);return z===128;}));
   ks.push(K);
  }
 }
}
text({patterns:ks.length,bank:rows(mask).length});
const pack=(K,s)=>K.reduce((b,k,t)=>b|(rt(k,s)<<BigInt(255*t)),0n);
function audit(m,max=2,retrieve=false){
 const chosen=rows(m), order=chosen.map(x=>[x,(x/255)|0,x%255]), constraints=new Map(), hist=[0,0,0,0];
 for(let i=0;i<ks.length;i++){
  const K=ks[i];let once=0n,twice=0n,thrice=0n,fourth=0n;
  for(const [x,j,l] of order){
   const p=rt(K[j],l);
   if(max===3)fourth|=thrice&p;
   if(max>=2)thrice|=twice&p;
   if(max>=1)twice|=once&p;
   once|=p;
   if((max===3?fourth:max===2?thrice:max===1?twice:once)===G)break;
  }
  if(once!==G){hist[0]++;if(!retrieve)return {hist,constraints};}
  const highs=max===3?G^fourth:max===2?G^thrice:max===1?G^twice:0n;
  for(let b=highs;b;b&=b-1n){
   const bit=b&-b, s=bit.toString(2).length-1;
   const edges=pack(K,s), hit=edges&m;
   if(i<0)throw Error();
   if(!constraints.has(edges))constraints.set(edges,hit);
  }
 }
 for(const h of constraints.values())hist[!h?0:(h&(h-1n))===0n?1:2]++;
 return {hist,constraints};
}

function compress(m){
 const {hist,constraints}=audit(m,2,true);
 if(hist[0])throw Error("initial bank invalid");
 const singles=Array(765).fill(H), pairs=new Map(), inb=rows(m), pos=new Map(bin.map((x,i)=>[x,i]));
 for(const [edge,h] of constraints){
  const x=h&-h, y=h^x;
  if(y===0n)singles[pos.get(x)]&=edge;
  else pairs.set(h,(pairs.get(h)??H)&edge);
 }
 for(const t of inb)if(singles[t]===H)return {m:m^bin[t],hist,fix:[t]};
 for(let i=0;i<inb.length;i++)for(let j=i+1;j<inb.length;j++){
  const u=inb[i],v=inb[j], uv=bin[u]|bin[v];
  const r=singles[u]&singles[v]&(pairs.get(uv)??H)&(H^m);
  if(r){const w=r&-r;return {m:(m^uv)|w,hist,fix:[u,v,pos.get(w)]};}
 }
 return {m,hist,fix:null};
}

const probe=compress(mask);
if(probe.fix!==null||String(probe.hist.slice(0,3))!=="0,2109,6500")throw Error("two-for-one audit");
const z=audit(mask,3,true);
const known=rows(mask), newrows=rows(H^mask), singles=Array.from({length:765},()=>[]), doubles=new Map(), triples=new Map();
let ct=[0,0,0,0];
for(const [e,h] of z.constraints){
 const a=h&-h, b=(h^a)&-(h^a), c=h^a^b, n=c?3:b?2:1;
 ct[n]++;
 if(n===1)singles[a.toString(2).length-1].push(e&(H^mask));
 else if(n===2){if(!doubles.has(h))doubles.set(h,[]);doubles.get(h).push(e&(H^mask));}
 else {if(!triples.has(h))triples.set(h,[]);triples.get(h).push(e&(H^mask));}
}
if(z.hist[0])throw Error("bank");
const need=newrows.map(i=>known.map(p=>singles[p].reduce((r,e)=>e&bin[i]?r:r&e,H^mask)));
let found=null, check=0, pairtrials=0;
outer:for(let i=0;i<newrows.length;i++)for(let j=i+1;j<newrows.length;j++){
 const b1=bin[newrows[i]], b2=bin[newrows[j]], add=b1|b2;
 const fit=known.filter((p,l)=>need[i][l]&b2);
 if(fit.length<3)continue;pairtrials++;
 for(let u=0;u<fit.length;u++)for(let v=u+1;v<fit.length;v++){
  const a=bin[fit[u]],b=bin[fit[v]];
  if(!(doubles.get(a|b)??[]).every(e=>e&add))continue;
  for(let w=v+1;w<fit.length;w++){const c=bin[fit[w]];check++;
   if((doubles.get(a|c)??[]).every(e=>e&add)&&(doubles.get(b|c)??[]).every(e=>e&add)&&(triples.get(a|b|c)??[]).every(e=>e&add)){
    found=[fit[u],fit[v],fit[w],newrows[i],newrows[j]];mask=(mask^a^b^c)|add;break outer;
   }
  }
 }
}

if(String(ct)!=="0,2109,6500,14785"||String(found)!=="82,217,736,248,341")
 throw Error("three-for-two audit");
if(rows(mask).length!==356||audit(mask,0,false).hist[0])throw Error("reduced bank");

```
