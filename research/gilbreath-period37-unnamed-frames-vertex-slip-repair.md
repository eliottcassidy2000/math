# Unnamed period-37 frames: a common vertex slip is cheaper to repair

Use the [Frobenius-paired ternary bag](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md). There are two physical fault models: change the reference sheet at one unknown vertex in both frames, or change it there in only one unknown frame. Either fault is optional. The exact fixed supplementary named vertex-membership budgets, for clean / one erased / one wrong membership, are **8 / 12 / 17** and **9 / 14 / 17**, respectively. The latter budgets match the [single calibrated bag result](https://github.com/eliottcassidy2000/math/blob/69774b6c6d1a6691ac5e8369a6cacc44693ca5a6/research/gilbreath-period37-one-vertex-frame-slip-exact-membership-budget.md), but the mechanisms differ.

A common slip changes both edge signs on the star; the agreement flags are untouched. Exactly the 126 two-candidate fibers with equal flags admit an ambiguous answer after an optional slip. A slip in only one frame also changes the flags; now 450 fibers admit ambiguity. These yield respectively 72 and 270 distinct nonzero symmetric differences of vertex supports.

To prove a bank optimal, in each two-candidate fiber compare all reachable ternary bags allowing a different hypothetical slip under each candidate. If the reachable sets overlap, a bank must intersect the support difference at least once for clean membership, twice for an erasure, and three times for a wrong reply (the radius-one binary balls otherwise overlap). These conditions suffice: every color fiber has at most two objects, and these probes concern physical vertices, not frame-dependent signs. Exhaust all binary banks in the replay below. The smallest witnesses as integer bitmasks (bit 0 denotes vertex 1) are 14794, 63870, 131071 for a common slip and 31852, 98031, 131071 for a single-frame slip. In either model, with clean feedback, just one support read on a differing vertex suffices when the bag is ambiguous. These are location-recovery budgets, not fault-location budgets or a prime-gap bound.

```js
const q=1<<18;
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function pw(u,n){let v=[1,0];while(n){if(n&1)v=M(v,u);u=M(u,u);n>>=1}return v}
let t=Array.from({length:37},(_,i)=>pw([217303,134320],i)[1]);
let gen=pw([2,0],1533)[0], ix=new Map(Array.from({length:171},(_,i)=>[pw([gen,0],i)[0],i]));
let C={};for(let i=1;i<=18;i++)for(let j=i+1;j<=18;j++){let inv=pw([m(t[i],t[j]),0],q-2)[0];C[i*32+j]=[j-i,i+j].map(k=>ix.get(pw([m(t[k],inv),0],511)[0]))}
const p=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1};
let D=new Map();for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)for(let d=c+1;d<=18;d++)for(let v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){let e=v.map((x,i)=>[x,v[(i+1)%4]].sort((x,y)=>x-y));for(let s=0;s<16;s++){let A=e.map(([x,y],i)=>[C[x*32+y][s>>i&1],(1<<(x-1))^(1<<(y-1)),s>>i&1]).sort((x,y)=>x[0]-y[0]);let k=A.map(x=>x[0]).join();if(!D.has(k))D.set(k,[]);D.get(k).push(A)}}
const B=[...D.values()].filter(x=>x.length>1);
const R=(A,g)=>A.reduce((s,[,m,b],i)=>s|((p(m&g)^b)<<i),0);
const F=g=>{let h=0;for(let i=1;i<=18;i++){let j=2*i;h|=((g>>(i-1)&1)^(j>18?1:0))<<(Math.min(j,37-j)-1)}return h&(1<<17)?h^((1<<18)-1):h};
const sig=(A,gs)=>gs.map(g=>R(A,g)).sort((a,b)=>a-b).join();
const bad=gs=>B.filter(([A,Z])=>sig(A,gs)===sig(Z,gs)).length;
const pairs=B.filter(([A,Z])=>sig(A,[70844,105457])===sig(Z,[70844,105457]));

const H={}, U={};let collisions=0;
for(const [A,Z] of B) {
 const x=R(A,70844),y=R(A,105457),a=R(Z,70844),b=R(Z,105457);
 const cut=x^y, other=a^b, d=(cut^other)|((x&y)^(a&b));
 H[d]=(H[d]||0)+1;if(cut===other)U[d]=(U[d]||0)+1;
 if(sig(A,[70844,105457])===sig(Z,[70844,105457]))collisions++;
}
const must=(v)=>{if(!v)throw Error("certificate mismatch")};
must(B.length===486&&D.size===146394&&B.every(z=>z.length===2&&new Set(z[0].map(row=>row[0])).size===4));
must(collisions===0&&!H[0]);
must([H[1],H[2],H[4],H[8]].join()==="24,30,30,24");
must(Object.values(U).reduce((s,n)=>s+n,0)===126);
must(F(70844)===105457&&F(105457)===70844);
console.log({H,U,collisions});

// A defect is allowed but not required; its site can differ under the two hypotheses.
const V=Array.from({length:18},(_,i)=>1<<i);
const modes={common:f=>[[f,f]],single:f=>[[f,0],[0,f]]};
function ternary(A,[f,g]) {
 return A.reduce((s,[,m,b],i)=>s+((p(m&(70844^f))^b)+(p(m&(105457^g))^b))*3**i,0);
}
const wt=x=>x.toString(2).replace(/0/g,'').length;
for(let mode in modes) {
 const opts=[[0,0],...V.flatMap(modes[mode])];
 let n=0;const supports=new Set();
 for(const [A,Z] of B){
  const r=new Set(opts.map(o=>ternary(A,o)));
  if(opts.some(o=>r.has(ternary(Z,o)))){
   n++;supports.add(A.reduce((x,e)=>x|e[1],0)^Z.reduce((x,e)=>x|e[1],0));
  }
 }
 const U=[...supports],costs=[];
 must(!U.includes(0));
 for(let d=1;d<=3;d++){
  let best=19;
  for(let m=1;m<1<<18;m++) if(wt(m)<best&&U.every(s=>wt(s&m)>=d))best=wt(m);
  costs.push(best);
 }
 must([n,U.length,...costs].join()===(mode==='common'?'126,72,8,12,17':'450,270,9,14,17'));
 console.log(mode,n,U.length,costs);
}

```
