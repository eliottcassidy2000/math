# The one-exception 105-clock has a single oriented translation defect

[Shannon's 105-clock](https://github.com/eliottcassidy2000/math/blob/d51f25947600ed3fb336a9585ada174c182d74ce/research/gilbreath-fourgram-period-exception-frontier-shared-vs-separate.md) absorbs the gap-12 exception into the entire residue class 12 mod 105. Here the two width-13 tapes have the same pinned four-gram record, and their start phases come from placing them at an actual displacement on one line. There is no requirement that the displacement vanish at the wheel primes.

**Only one oriented displacement mod 7 can break that particular clock:** the depth-6 tape must start 1 mod 7 after the depth-8 tape, using a signed difference. If the first tape on the line has not been identified, either ±1 is possible. At every other displacement the clock remains valid, even allowing independent starts at the other wheel primes. The shortest same-line wheel counterexample has **hull 912**: the depth-6 tape goes first, the depth-8 tape starts 510 later, and both windows have span 402. The disputed slot-9 values are 8 and 117; the common final half-gap is 5.

## Exact argument

The only new failures compared with Hardy's two-exception reader can involve a changed value x>12, x=12 mod 105, and a literal gap already read as one. The pinned first-hit enumeration in the 105-clock proof produces 36 templates. Keep its independent prime tests away from 7. At prime 7, rotate the offset residue mask of the second tape by h, rather than combining two unshifted masks. There are zero surviving templates for h=0,2,3,4,5,6 and two for h=1. The two are the *same* pair below, except one identifies z=x and the other leaves z free:
```
A = 1 2 4 8 10 8 10 8 x 10 8 10 z
B = 1 2 4 8 10 8 x 10 8 10 8 10 z .
```
For these templates the legal mod-7 residues of A and B force the signed displacement +1. Both rows have the same record. The supplied literal winning pair has failures 8 and 6 and gives a unique wheel winner in the bounded hull search. To make the search exhaustive note that L=2(79+x+z), x≥117, and L+2≤912; check both orders and all compatible overlaps as in the [joint-hull proof](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md). There are no claims about actual attainment here. Dickson plus separate large composite guards would realize the displayed placement.

### Replay A: append to Shannon's enumeration immediately before its `const P=[2,3,5,7...` line

```js
const W=[2,3,5,7,11,13,17,19,23], mod=(x,p)=>(x%p+p)%p;
const bit=r=>r===12||r!==16&&[1,3,4,8].includes(r%15);
function chart(a,b,V,u,p,h){
 const w=V.map(r=>r===null?-1:r%p);w[u]=12%p;
 const unknown=w.findIndex(r=>r<0);
 const mask=(g)=>{let s=0,m=1;for(const i of g){s=(s+2*w[i])%p;m|=1<<s;}return m;};
 for(let r=0;r<(unknown<0?1:p);r++){
  if(unknown>=0)w[unknown]=r;
  const x=mask(a),y=mask(b),all=(1<<p)-1;
  if(h===null){if(x!==all&&y!==all)return true;}else{
   const Y=((y<<h)|(y>>(p-h)))&all;if((x|Y)!==all)return true;
  }
 }return false;
}
const fail=Array.from({length:7},()=>[]);
for(const [a,b,V] of keep.values()){
 const j=V[a[8]]===null?a[8]:V[b[8]]===null?b[8]:-1;if(j<0)continue;
 const r=V[a[8]===j?b[8]:a[8]];if(!bit(r))continue;
 if(!W.filter(p=>p!==7).every(p=>chart(a,b,V,j,p,null)))continue;
 const ent=[a,b,V,j,r];for(let h=0;h<7;h++)if(chart(a,b,V,j,7,h))fail[h].push(ent);
}
if(fail.map(f=>f.length).join()!=="0,2,0,0,0,0,0")throw Error("shift screen");
const R=(x,z)=>[[1,2,4,8,10,8,10,8,x,10,8,10,z],[1,2,4,8,10,8,x,10,8,10,8,10,z]];
for(const [a,b,V,j,r] of fail[1]){
 const [A,B]=[a,b].map(w=>w.map(i=>V[i]??(i===j?117:5)));
 if(JSON.stringify([A.slice(0,12),B.slice(0,12)])!==JSON.stringify(R(117,5).map(x=>x.slice(0,12)))||r!==8)throw Error("wrong template");
}
```

### Replay B: standalone hull calculation

```js
const P=[2,3,5,7,11,13,17,19,23], off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
const rows=(x,z)=>[[1,2,4,8,10,8,10,8,x,10,8,10,z],[1,2,4,8,10,8,x,10,8,10,8,10,z]];
const fail=w=>{for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;};
const wheel=(w,p)=>new Set(w.map(x=>x%p)).size<p;
const stable=(X,Y,h)=>h>X.at(-1)||(X.filter(t=>t>=h).every(t=>Y.includes(t-h))&&Y.filter(t=>t+h<=X.at(-1)).every(t=>X.includes(t+h)));

let out=[];
for(let x=117;2*(79+x+1)+2<=912;x+=105)
 for(let z=1;2*(79+x+z)+2<=912;z++){
  const [a,b]=rows(x,z),[A,B]=[off(a),off(b)],L=A.at(-1);
  if(fail(a)===fail(b)||!P.every(p=>wheel(A,p)&&wheel(B,p)))continue;
  for(const rev of [false,true]){
   const [X,Y]=rev?[B,A]:[A,B];
   for(let h=rev?6:8;h+L<=912;h+=14)
    if(stable(X,Y,h)&&P.every(p=>wheel([...X,...Y.map(t=>t+h)],p)))
     out.push([x,z,rev,h,L,fail(a),fail(b)]);
  }
 }
if(JSON.stringify(out)!==JSON.stringify([[117,5,true,510,402,8,6]]))throw Error(JSON.stringify(out));

```
