const assert=(p,msg)=>{if(!p)throw Error(msg)};
const bits=x=>{const a=[];for(;x;x&=x-1)a.push(x&-x);return a;};
const take=(N,k)=>{const a=[];for(let x=0;x<(1<<N);x++)if(bits(x).length===k)a.push(x);return a;};
const subset=(x,y)=>(x&y)===x, key=K=>[...K].sort((a,b)=>a-b).join(",");
function boundary(U){return bits(U).map(b=>U^b);}
function move(K,U,S){
 const T=U^S;
 if(!S||!T)return null;
 const after=K.filter(f=>!subset(S,f)), before=K.filter(f=>subset(S,f)), expected=bits(T).map(b=>U^b);
 if(K.some(f=>subset(T,f))||key(before)!==key(expected))return null;
 return [...after,...bits(S).map(b=>U^b)];
}
function moves(K,N){
 const out=[];
 for(const U of take(N,6))for(let S=(U-1)&U;S;S=(S-1)&U){
  const L=move(K,U,S);if(L)out.push({U,S,L,a:6-bits(S).length,b:bits(S).length});
 }return out;
}
function diff(X,Y){return [...X.filter(a=>!Y.includes(a)),...Y.filter(a=>!X.includes(a))];}
const N=8, standard=boundary(63);
for(const S of bits(63).flatMap(a=>bits(63^a).map(b=>a|b)))assert(move(standard,63,S)===null,"unseen other side");
let states=[standard], already=new Set([key(standard)]), seen=new Map();
for(let i=0;i<states.length&&seen.size<5;i++){
 const K=states[i];
 for(const m of moves(K,N)){
  assert(key(diff(K,m.L))===key(boundary(m.U)),"six flip support");
  assert(key(move(m.L,m.U,m.U^m.S))===key(K),"inverse");
  if(!seen.has(m.a))seen.set(m.a,[K.length,m.L.length,i]);
  const z=key(m.L);if(!already.has(z)){already.add(z);states.push(m.L);}
 }
}
assert(seen.size===5,"all types found");
function parityBoundary(K){let s=new Set();for(const f of K)for(const t of boundary(f)){if(s.has(t))s.delete(t);else s.add(t);}return s.size;}
for(const K of states)assert(parityBoundary(K)===0,"not a mod-two cycle");
console.log([...seen.entries()],states.length);
