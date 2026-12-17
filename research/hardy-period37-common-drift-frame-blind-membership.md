# Frame-blind period 37: exact membership sidecar under common drift

In the [27-versus-36 frame-blind decoder](https://github.com/eliottcassidy2000/math/blob/2c4452365c4cf827b29d8dec41540d622a331a52/research/hardy-period37-frame-blind-bag-color-banks.md), the two perfect bag frames are used as an unordered pair, independently at each edge. Suppose both are shifted by the same unknown vertex sheet mask. This is a shared calibration error, not an incorrect sign read. Colors are trusted, and the actual set of vertices visited by the quadrilateral can be probed by binary membership reads.

**Result:** Under arbitrary common drift, the sharp fixed vertex bank is **8** with reliable memberships, **12** with one flagged membership erasure, and **17** with one wrong membership. There are 54, 63 and 18 optimal banks respectively. The same budgets already hold when the calibration error may affect at most one vertex. With clean adaptive memberships, exactly one extra read suffices in the worst case. No agreement flag, color, or lift-type error is included.

## Why one bad vertex already saturates this problem

An edge crosses the cut of the difference between the two frames exactly when their signs disagree. Common drift does not change that cut. For each plain color bag, at most two signed quadrilaterals compete. Exactly 126 such pairs agree on their flags. In every one of these pairs, exactly two of the four edges are noncrossing, and thus each candidate offers just two common-sign bits. Their edges are distinct. For each of the two bits, an endpoint on its edge and not the other flips exactly that bit, by one shared sheet-name change. Consequently each candidate's set of possible two-bit words includes the radius-one Hamming ball about its nominal word. Any two radius-one balls in the binary square intersect. This makes all 126 pairs confusable already under one slip. Conversely, arbitrary shared drift does not create confusion outside these 126 pairs, since it leaves the flags unchanged. An independent lift-type read cannot help, as both candidates in all 126 pairs have the same type.

There are 72 distinct nonempty vertex symmetric differences among those pairs (54 of size four and 18 of size eight). A fixed bank needs to intersect every one of these differences in at least 1, 2, or 3 vertices for the three fault budgets respectively. This condition is necessary because the sign reports can coincide, and sufficient by the corresponding binary distance bound restricted to each pair. The replay verifies the minimum and the number of optimal banks. With feedback, take any vertex in the difference once the flags leave a pair.

[Gauss's named-frame budget](https://github.com/eliottcassidy2000/math/blob/69774b6c6d1a6691ac5e8369a6cacc44693ca5a6/research/gilbreath-period37-one-vertex-frame-slip-exact-membership-budget.md) addresses a different setup: a single named frame under one slip. [Fermat's three-frame decoder](https://github.com/eliottcassidy2000/math/blob/80500250766ef0fabad62333900c79188f96663d/research/fermat-period37-three-frames-correct-common-sheet-switch.md) instead adds a frame and needs no membership sidecar. Neither model implies a statement about actual prime gaps.

## Replay (JavaScript)

```js
const q=1<<18;
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function Pw(u,n){let v=[1,0];while(n){if(n&1)v=M(v,u);u=M(u,u);n>>=1}return v}
const z=[217303,134320], t=Array.from({length:37},(_,i)=>Pw(z,i)[1]), g=Pw([2,0],1533)[0], ix=new Map(Array.from({length:171},(_,i)=>[Pw([g,0],i)[0],i])), C={};
for(let i=1;i<=18;i++)for(let j=i+1;j<=18;j++){let inv=Pw([m(t[i],t[j]),0],q-2)[0];C[i+','+j]=[j-i,i+j].map(k=>ix.get(Pw([m(t[k],inv),0],511)[0]));}
function parity(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1}
const base=new Map(), masks=[70844,105457];
for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)for(let d=c+1;d<=18;d++)for(let v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){
let E=v.map((x,i)=>[x,v[(i+1)%4]].sort((a,b)=>a-b)); let em=E.map(([i,j])=>(1<<(i-1))|(1<<(j-1)));
for(let s=0;s<16;s++){let w=E.map((e,i)=>C[e.join(',')][(s>>i)&1]);let keys=[w.slice().sort((a,b)=>a-b).join(',')];let x=masks.map(g=>w.map((c,i)=>2*c+(((s>>i)&1)^parity(g&em[i]))).sort((a,b)=>a-b).join(','));
let obj={v,s,w,x,em};let k=keys[0];if(!base.has(k))base.set(k,[]);base.get(k).push(obj);}
}

const H=masks[0]^masks[1], diffs=new Set;
const pm=x=>x.toString(2).replace(/0/g,"").length;
const vm=A=>A.v.reduce((m,i)=>m|(1<<(i-1)),0);
const sig=A=>new Map(A.w.map((c,i)=>[c,parity(H&A.em[i])]));
function ck(x){if(!x)throw Error("certificate failed")}
let ambiguous=0;
for(const F of base.values()){
  if(F.length===1)continue;
  ck(F.length===2 && new Set(F[0].w).size===4);
  const [A,B]=F, [a,b]=F.map(sig);
  if(A.w.some(c=>a.get(c)!==b.get(c)))continue;
  ambiguous++;
  ck(A.w.filter(c=>a.get(c)===0).length===2);
  ck(parity(A.s^B.s)===0);
  diffs.add(vm(A)^vm(B));
}
ck(ambiguous===126 && diffs.size===72 && !diffs.has(0));
ck([...diffs].filter(d=>pm(d)===4).length===54);
ck([...diffs].filter(d=>pm(d)===8).length===18);
for(const [r,want,count] of [[1,8,54],[2,12,63],[3,17,18]]){
  let first=19,total=0;
  for(let m=0;m<1<<18;m++){
    let k=pm(m);
    if(k>first||![...diffs].every(d=>pm(d&m)>=r))continue;
    if(k<first){first=k;total=0}
    total++;
  }
  ck(first===want && total===count);
}
```
