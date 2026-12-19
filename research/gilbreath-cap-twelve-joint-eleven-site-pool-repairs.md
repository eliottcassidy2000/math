# An eleven-site pool attains both fastest noiseless deadlines

[Euler's extension result](https://github.com/eliottcassidy2000/math/blob/78733838c7bfe63b6859c746cc6296cac0f689ab/research/euler-cap-twelve-calibrated-pool-extension.md) needs twelve sites if the specified ten-site self-calibrating pool K must be kept intact. If one installed site can be retired, **eleven sites suffice and are optimal** for a single pool serving both modes. This does not require using the same decision tree in both modes. The separate lower bound for fast known-phase decoding already [requires eleven sites](https://github.com/eliottcassidy2000/math/blob/df296eff93ce6a029fbe012f1a435c4bd854eea9/research/gilbreath-cap-twelve-optimal-fast-noiseless-prepared-pools.md).

One witness replaces site 156 by 158 and adds 90:

    K = [57,31,132,11,156,149,23,107,69,95]
    J = [57,31,132,11,158,149,23,107,69,95,90]

On J, the known-phase tree starts at 90 and needs five reads. The unknown-phase tree starts at 23 and needs six. Thus one retirement and two additions are optimal for reducing the installed pool to eleven sites while hitting both deadlines: zero retirements would be a forbidden one-site extension.

## All nearest eleven-site repairs

Among pools retaining exactly nine of K and adding two new sites, **38** physical choices attain both deadlines. They are exactly:

| Retire | Add one from | Add one from | Count |
|---|---|---|---:|
| 57 | {60,65} | {35,36,38,39,40,42,43,45,48,49,50,52,53,54} | 28 |
| 156 | {153,158} | {74,76,82,88,90} | 10 |

Every one of the 38 can start the unknown-phase tree at either site 23 or site 107, and has **no common first site** that starts fastest trees for both modes. There are also six nearest pools hitting the known-phase deadline but missing the unknown-phase deadline, all retiring site 23. This is an edit-distance classification relative to the specified K, not a count of every joint eleven-site pool.

## Finite replay

For each raw site record its normalized column on the 32 templates. Columns equal up to complement define the same unordered cuts. For unknown phase and first site p, the first reply is compatible with one phase for every shape. The remaining columns, with that reply removed, are the relative columns b_j+b_p. Thus an unknown-phase fastest first site is exactly one whose relative columns admit a five-step perfect split tree. A common first site must also split the original known-phase set into two halves each admitting four further steps.

Use A from the wheel replay. Group additions by cut class to count their physical multiplicities exactly.

~~~js
const W=[...A.values()], K=[57,31,132,11,156,149,23,107,69,95];
const V=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>s|(((w[j]>>1)&1)<<i),0));
const norm=x=>x&1?~x:x;
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function perfect(C){
 C=[...new Set(C.map(norm))].filter(Boolean);
 const memo=new Map();
 function go(S){
  const n=pc(S);if(n<=1)return true;
  if(memo.has(S))return memo.get(S);
  for(const m of C){
   const a=S&m;
   if(2*pc(a)===n&&go(a)&&go(S^a)){memo.set(S,true);return true;}
  }
  memo.set(S,false);return false;
 }
 return go;
}
const classes=new Map();
for(let i=0;i<165;i++)if(!K.includes(i)){
 const x=norm(V[i]);if(!classes.has(x))classes.set(x,[]);classes.get(x).push(i);
}
const F=[...classes], expected={
 57:[[60,65],[35,36,38,39,40,42,43,45,48,49,50,52,53,54]],
 156:[[153,158],[74,76,82,88,90]]
};
let totals={};
for(const x of K){
 const G=K.filter(j=>j!==x).map(j=>norm(V[j]));
 let known=0,both=0;
 for(let i=0;i<F.length;i++)for(let j=0;j<=i;j++){
  const [a,H]=F[i],[b,L]=F[j], w=i===j?H.length*(H.length-1)/2:H.length*L.length;
  if(!w)continue;
  const J=G.concat([a,b]), easy=perfect(J);
  if(!easy(-1))continue;
  known+=w;
  const piv=[...new Set(J)].filter(m=>perfect(J.map(n=>n^m))(-1));
  if(!piv.length)continue;
  both+=w;
  if(!expected[x]||!(H.every(i=>expected[x][0].includes(i))&&L.every(i=>expected[x][1].includes(i))||
     L.every(i=>expected[x][0].includes(i))&&H.every(i=>expected[x][1].includes(i))))
    throw Error("unexpected near repair");
  if(piv.length!==2||!piv.includes(norm(V[23]))||!piv.includes(norm(V[107]))||
     piv.some(m=>pc(m)===16&&easy(m)&&easy(~m)))
    throw Error("first-site mismatch");
 }
 totals[x]=[known,both];
}
if(W.length!==32||K.some(x=>String(totals[x])!==String(x===57?[28,28]:x===156?[10,10]:x===23?[6,0]:[0,0])))
 throw Error("incorrect physical census");
const J=[57,31,132,11,158,149,23,107,69,95,90], raw=J.map(j=>V[j]);
if(!perfect(raw)(-1)||!perfect(raw.map(m=>m^V[23]))(-1))
 throw Error("joint witness failed");
~~~

The measured object remains the finite set of admissible maximal cap-twelve templates. There is no consequence here for arbitrary consecutive-prime windows or a Rule 30 prize.
