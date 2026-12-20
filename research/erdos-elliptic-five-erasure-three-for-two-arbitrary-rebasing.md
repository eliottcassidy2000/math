# Three-for-two trades also fail with arbitrary rebasing

None of the twelve cyclic 27-lane five-erasure trace banks yields a 26-lane bank by removing three distinct lanes and inserting two distinct nonzero lanes, even if all nine named rows can change. The largest eligible span is **four**, not nine. This extends [Euclid's fixed-name three-for-two obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/ef677ef7547ad8623d8c939fd2b6012ed35f6578/abstract-concepts/elliptic-five-erasure-26-three-for-two-cyclic-trades.md) and the [two-for-one arbitrary-rebasing census](https://github.com/eliottcassidy2000/math/blob/dcca4ad6382eb3aac534f3f84778e8b950c33705/research/erdos-elliptic-five-erasure-cyclic-trades-arbitrary-rebasing.md). The unrestricted minimum remains 26 or 27.

For each deletion triple, maximize the eligible rank over the two insertions. In the cyclic seed orbit of (3,11,37), **2,799** triples have maximum rank three and **126** have maximum four, per source bank. In the orbit of (3,11,41), the respective counts are **2,673** and **252**. Witnesses of rank four:

| source seed triple | delete | insert | eligible coefficient masks |
|---|---|---|---|
| 3,11,37 | 3,48,37 | 117,243 | 1,2,4,32 |
| 3,11,41 | 3,48,41 | 121,163 | 1,2,4,32 |

Both witnesses have ambient minimum distance eight. Eligibility is much stronger than ambient distance. The finite result does not give rational elliptic rank.

### Finite reduction

The twelve cyclic sources form two six-element orbits under unit multipliers modulo 9, as in the two-for-one census. Within each source, the nine rotations act on deletion triples. Burnside's count is (2925+9+9)/9=327: the two order-three rotations each fix nine triples and the six order-nine rotations fix none. Keeping one deletion per orbit suffices, then weight each observed maximum by the orbit size.

A named row has final weight from seven to nine by the [26-lane incidence bound](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md). Thus original row weights outside 5–12 are impossible. For each prospective row u and competitor w, use only one of w,w+u since they coincide outside u. Read the projected weight after deletion. At weight four both insertions must add one; at weight five one insertion must add one; below four the candidate name is impossible. A new lane x adds one exactly when u·x=0 and w·x=1. These are the same deletion-sensitive named reads as in the [Golay puncture ledger](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md), but now each distance-five test may be paid by either new lane. The replay only uses necessary eligibility and doesn't filter on ambient distance, so that omission cannot hide a feasible trade.

### Replay

```js
function triple(L) {
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const parity=Uint8Array.from({length:512},(_,x)=>pc(x)&1);
const W=Int32Array.from({length:512},(_,u)=>L.reduce((m,c,i)=>m|(parity[u&c]<<i),0));
const options=[];
for(let u=1;u<512;u++){
 const h=pc(W[u]);if(h<5||h>12)continue;
 const q=[];let ok=true;
 for(let w=1;w<512;w++)if(w<(w^u)){
  const mask=W[w]&~W[u], d=pc(mask);
  if(d<4){ok=false;break;}if(d<=8)q.push([w,mask,d]);
 }
 if(ok)options.push([u,h,q]);
}
const M=Array.from({length:512},(_,u)=>{let r=new Uint32Array(16);for(let x=0;x<512;x++)if(parity[u&x])r[x>>5]|=1<<(x&31);return r;});
const basis=new Uint16Array(512*512*9),cnt=new Uint8Array(512*512);
const hist=Array(10).fill(0);let peak=null, tested=0, represented=0;
const B=new Map(L.map((x,i)=>[x,i]));
const shift=Array.from({length:9},(_,d)=>L.map(x=>B.get(((x<<d)|(x>>(9-d)))&511)));
for(let i=0;i<25;i++)for(let j=i+1;j<26;j++)for(let k=j+1;k<27;k++){
 const dm=(1<<i)|(1<<j)|(1<<k);
 const orbit=new Set(shift.map(p=>(1<<p[i])|(1<<p[j])|(1<<p[k])));
 if(dm!==Math.min(...orbit))continue;
 tested++;represented+=orbit.size;
 const keep=new Uint32Array(16).fill(0xffffffff);keep[0]^=1;
 for(let a=0;a<27;a++)if(!(dm>>a&1))keep[L[a]>>5]^=1<<(L[a]&31);
 let high=0;
 basis.fill(0);cnt.fill(0);
 for(const [u,h,q] of options){
  const hu=h-pc(W[u]&dm);if(hu<5||hu>9)continue;
  let fail=false,A=[],D=[];
  for(const [w,m,d] of q){let z=d-pc(m&dm);if(z<4){fail=true;break;}if(z===4)A.push(w);if(z===5)D.push(w);}
  if(fail)continue;
  let ybase=keep.slice();
  if(A.length){for(let b=0;b<16;b++){ybase[b]&=~M[u][b];for(let w of A)ybase[b]&=M[w][b];}}
  for(let x=1;x<511;x++){
   if(!((keep[x>>5]>>>(x&31))&1))continue;
   let ux=parity[u&x];
   if(hu+ux>9||hu+ux<6||A.some(w=>ux||!parity[w&x]))continue;
   let todo=ux?D:D.filter(w=>!parity[w&x]);
   let requireZero=hu+ux===9||todo.length>0, requireOne=hu+ux===6;
   if(requireZero&&requireOne)continue;
   for(let b=x>>5;b<16;b++){
    let m=ybase[b];
    if(b===(x>>5))m&=(x&31)===31?0:(-1<<((x&31)+1));
    if(requireZero)m&=~M[u][b];if(requireOne)m&=M[u][b];
    if(todo.length){
     if(ux){for(let w of todo)m&=M[w][b];}
     else { // If x helps, y may be in u's support; otherwise y must help.
      for(let w of todo)m&=M[w][b];
     }
    }
    for(;m;m&=m-1){
     const y=(b<<5)+(31-Math.clz32(m&-m)),idx=(x<<9)|y;
     let z=u;
     while(z){const p=9*idx+31-Math.clz32(z);if(basis[p])z^=basis[p];else{basis[p]=z;let r=++cnt[idx];if(!peak||r>peak.r)peak={i,j,k,x,y,r};high=Math.max(high,r);break;}}
    }
   }
  }
 }
 hist[high]+=orbit.size;
}
return {hist,peak,tested,represented};
}
const orb=x=>Array.from({length:9},(_,i)=>((x<<i)|(x>>(9-i)))&511);
for(let [s,expected] of [
 [[3,11,37],[0,0,0,2799,126,0,0,0,0,0]],
 [[3,11,41],[0,0,0,2673,252,0,0,0,0,0]]
]){
 const r=triple(s.flatMap(orb));
 if(String(r.hist)!==String(expected)||r.tested!==327||r.represented!==2925)throw Error("triple census");
 console.log(s,r);
}
```
