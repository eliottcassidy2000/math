# The unique right-boundary obstruction at width six and probe cap 16

[Hadamard's sixteen-strip witness](https://github.com/eliottcassidy2000/math/blob/1ca0a941da0a5eb9af5e5546136ff5066dc85faf/research/gilbreath-width-six-causal-cap17-common-right-cube.md) is globally minimal **among certificates confined to a single right-boundary class**. There is exactly one failing class: right boundary (1,1,1,1,1,1). Its whole fiber is {0,2}^5 × {1}. The other 913 classes each have some successful cap-16 drive if the observer knows that class in advance. Of those 913, 541 require distinguishing more than one left record and 372 are already resolved by the right boundary.

This concerns synthetic strips of width six and entries 0 through 3, ten appends, and positive alternating odd/even probes. For the first five appends every strip in a class gives the same observed outputs, so feedback cannot change its common drive. Conversely a successful drive proves every subset of that class separable. Combine uniqueness with Hadamard's exact 16-strip minimality inside the exceptional class. This is not a minimality claim for a causal obstruction spread over several right boundaries with a shared observed prefix.

The proof is an exact finite replay. Group all 4096 strips by the full right boundary. For a candidate drive refuse a group precisely when two identical new output words carry different left boundaries. Stop checking any group as soon as it has a witness. All admissible drives have eight choices at each of the five active probes. Later appends are immaterial to the checked outputs (their effect has not crossed the width), and the replay fills them by 1.

```js
const G=new Map();
for(let m=0;m<4096;m++){
 const s=Array.from({length:6},(_,i)=>(m>>(2*i))&3);
 let q=s.slice(),L=[],R=[];
 while(q.length){
  L.push(q[0]);R.push(q.at(-1));
  q=q.slice(1).map((v,j)=>Math.abs(v-q[j]));
 }
 const k=R.join("");
 if(!G.has(k))G.set(k,[]);
 G.get(k).push({s,l:L.join("")});
}
function obs(s,x){
 const a=s.slice();let z=0;
 for(let i=0;i<10;i++){
  for(let j=5;j>0;j--)a[j]=Math.abs(a[j-1]-a[j]);
  a[0]=Math.abs((x[i]??1)-a[0]);
  if(i>=5)z=32*z+a[5];
 }
 return z;
}
let C=[...G].filter(([k,v])=>new Set(v.map(o=>o.l)).size>1);
if(G.size!==914||C.length!==542)throw Error("initial groups");
for(let m=0;m<32768;m++){
 const x=Array.from({length:5},(_,i)=>1+(i%2)+2*((m>>(3*i))&7));
 C=C.filter(([k,v])=>{
  const P=new Map();
  for(const {s,l} of v){
   const z=obs(s,x);
   if(P.has(z)&&P.get(z)!==l)return true;
   P.set(z,l);
  }
  return false;
 });
}
if(C.length!==1||C[0][0]!=="111111")throw Error("exceptional class");
const v=C[0][1];
if(v.length!==32||v.some(({s})=>s[5]!==1||s.slice(0,5).some(a=>a!==0&&a!==2)))throw Error("cube");
```

Like the [finite root matching budget](https://github.com/eliottcassidy2000/abstract-structures/blob/b5a6d1e3bbee2d8c9e90d46cf1ae550f99a49d77/abstract-concepts/witt-two-moving-packets-exact-root-matching-precision.md), this places the entire worst-case obstruction inside one branch, but the exact statement is about the synthetic observation game, not the prime array or an arithmetic descent.
