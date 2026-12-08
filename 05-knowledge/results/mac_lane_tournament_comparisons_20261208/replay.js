// Hexagon reflection and explicit square witness.
{
const N=6, E=[];
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(j-i!==1&&j-i!==N-1)E.push([i,j]);
const ok=([a,b],[c,d])=>!((a<c&&c<b&&b<d)||(c<a&&a<d&&d<b));
const R=E.map(([a,b])=>E.findIndex(([c,d])=>c===5-b&&d===5-a));
const T=[];
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++)if(ok(E[i],E[j])&&ok(E[i],E[k])&&ok(E[j],E[k]))T.push((1<<i)+(1<<j)+(1<<k));
const ref=T.map(t=>T.indexOf(R.reduce((a,v,i)=>a|(((t>>i)&1)<<v),0)));
const gr=[];
for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
const m=T[i]&T[j];if(m&&(m&(m-1)))gr.push([i,j,m]);
}
const perm=gr.map(([i,j])=>gr.findIndex(([a,b])=>a===Math.min(ref[i],ref[j])&&b===Math.max(ref[i],ref[j])));
const edges=[];
for(let i=0;i<gr.length;i++)if(i<=perm[i])edges.push((1<<i)|(1<<perm[i]));
let masks=E.map((_,i)=>gr.reduce((a,[v,w,m],j)=>a|((m>>i&1)<<j),0));
function par(i){let p=0;while(i){p^=1;i&=i-1}return p}
const sq=E.flatMap(([a,b],i)=>b-a===3?[i]:[]);
const obs=new Set(),witness=[];
for(let b=0;b<(1<<edges.length);b++){
let a=0;for(let i=0;i<edges.length;i++)if(b>>i&1)a|=edges[i];
const w=masks.map(v=>par(v&a));if(w.some((v,i)=>v&&!sq.includes(i)))continue;
obs.add(sq.map(i=>w[i]).join(""));if(w.some(Boolean)&&witness.length===0)witness.push(gr.flatMap((e,i)=>a>>i&1?[e]:[]));
}
console.log({V:T.length,E:gr.length,faces:masks.map(v=>{let c=0;while(v){v&=v-1;c++}return c}),fv:ref.filter((r,i)=>r===i).length,fe:perm.filter((r,i)=>r===i).length,facePairs:R,obs:[...obs],witness, sq:sq.map(i=>E[i])});

 if([...obs].sort().join(",")!=="000,101")throw Error("hexagon face signs");
}
// Higher face ranks.
{
function census(N){
const E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(j-i!==1&&j-i!==N-1)E.push([i,j]);
const ok=([a,b],[c,d])=>!((a<c&&c<b&&b<d)||(c<a&&a<d&&d<b));
const k=N-3,T=[];
function choose(m,i,d){if(d===0){T.push(m);return}
for(let j=i;j<E.length;j++)if(E.every((e,l)=>!(m>>l&1)||ok(e,E[j])))choose(m|(1<<j),j+1,d-1)}
choose(0,0,k);
const A=[], ends=[]; const R=E.map(([a,b])=>E.findIndex(([c,d])=>c===N-1-b&&d===N-1-a)); 
const ref=T.map(t=>T.indexOf(R.reduce((m,j,i)=>m|(((t>>i)&1)<<j),0)));function pop(x){let m=0;while(x){x&=x-1;m++}return m}
for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if(pop(T[i]^T[j])===2){A.push(T[i]&T[j]);ends.push([i,j]);}
const S=new Map(),faces=[];
for(const [i,m] of A.entries())for(let j=0;j<E.length;j++)if(m>>j&1){
 const f=m^(1<<j);S.set(f,(S.get(f)||0n)|(1n<<BigInt(i)))
}
const pent=[],square=[];
function pop8(x){let m=0;while(x){x&=x-1n;m++}return m}
function rank(a){
 const basis=new Map();for(let s of a)while(s){const b=s&-s;if(basis.has(b))s^=basis.get(b);else{basis.set(b,s);break}}return basis.size
}
for(const [f,a] of S){const p=pop8(a);if(p===5)pent.push(a);else if(p===4)square.push(a);else throw Error("face");}
const er=ends.map(([i,j])=>ends.findIndex(([u,v])=>u===Math.min(ref[i],ref[j])&&v===Math.max(ref[i],ref[j])));
let cols=[];for(let i=0;i<A.length;i++)if(i<=er[i])cols.push((1n<<BigInt(i))|(1n<<BigInt(er[i])));
const compress=(a)=>cols.reduce((x,b,i)=>pop8(a&b)%2?x|(1n<<BigInt(i)):x,0n);
let all=rank(pent.concat(square));return {N,V:T.length,E:A.length,pent:pent.length,square:square.length,rankPent:rank(pent),rankAll:all,undetected:A.length-T.length+1-rank(pent), reflectedDefects:rank(pent.concat(square).map(compress))-rank(pent.map(compress))};
}
console.log([5,6,7,8,9].map(census));

const a=census(7);if(a.pent!==28||a.square!==28||a.undetected!==15||a.reflectedDefects!==7)throw Error("heptagon");
}
// Parity associator, pentagon and normalized gauge value.
{
const a=(x,y,z)=>x*y*z;for(let i=0;i<16;i++){
 const [w,x,y,z]=[0,1,2,3].map(j=>i>>j&1);
 if((a(w,x,y)^a(w,x^y,z)^a(x,y,z))!==(a(w^x,y,z)^a(w,x,y^z)))throw Error("pentagon");
}
console.log("Parity pentagon passed in all sixteen instances");
}
