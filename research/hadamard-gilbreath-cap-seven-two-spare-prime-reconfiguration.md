# Two spare primes are necessary and sufficient for zero-hole guard reconfiguration

For the cap-seven word 765154515673, [Erdős's one-hole graph](https://github.com/eliottcassidy2000/math/blob/ebf4f4d380cb667e32443563455095759b83bbff/research/erdos-gilbreath-cap-seven-one-hole-reconfiguration.md) connects all 96 full guards through prime 37 by changing one original prime at a time, allowing up to one momentarily unguarded hole. Replace that allowance by additional prime coordinates, insist every hole remain guarded, and still allow only one coordinate change per move. **Exactly two extra primes are needed.** Primes 59 and 61 work.

## A mobile slot is not the same as one vacant hole

For every spare prime q≥59, even offsets in the span 110 have distinct residues mod q (a collision would require a nonzero even difference divisible by q, hence at least 2q). Every named hole can therefore be guarded by the spare without hitting a mark. The spare also has a safe neutral residue because there are only 56 even offsets including marks and holes.

With one spare, project to the original phases. Keep any edge unless both endpoints miss a hole and those holes have distinct names. Such an edge cannot lift: it changes an original prime and therefore cannot retarget the spare. Every retained edge can lift, because the spare can be retargeted whenever the original phase is full. The graph captures connectivity exactly, not just an obstruction. In the component census the 96 full guards split as **54,28,7,5,2**.

The only other possible new primes are 41,43,47,53. Their rows can hit more than one hole, so the singleton argument cannot be assumed. The direct complete replay gives **54,28,5,4,3,2** at 41 and **54,28,7,5,2** at each of 43,47,53. Thus no single additional prime works.

## Why two suffice

Lift any path of the original one-hole graph. Leave the first spare on the currently missing hole while setting the second spare to the hole that will be exposed next. Then change the original coordinate. Alternate roles when necessary; at a full guard return both spares to neutral. No intermediate state has an exposed hole or a hit on a mark. A projected path of length L uses at most L−1 preparations plus two endpoint resets, for at most 2L+1 moves. The original diameter bound 14 gives an upper bound of 29 moves in the repaired graph, not a claimed sharp diameter.

The two-spare upper bound applies to any finite one-hole phase path after choosing two primes beyond half the even-offset span (large enough also to supply neutral residues). It separates a vacancy in the quotient from a named physical register in the lift. Neither graph says where the marks are simultaneously prime.

## Exact replay (Node)

The first block reproduces the [96 full phases](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md), then tests the projected singleton graph and all four exceptional primes.

~~~js
function guard(word, cap){
 const marks=[0];for(const g of word)marks.push(marks.at(-1)+2*Number(g));
 const holes=Array.from({length:marks.at(-1)/2},(_,i)=>2*i).filter(x=>!marks.includes(x));
 const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(i=>p%i);
 const U=(1n<<BigInt(holes.length))-1n, bit=(i)=>1n<<BigInt(i);
 let banks=[];
 for(let p=3;p<=cap;p+=2){if(!prime(p))continue;const opt=[];for(let a=0;a<p;a++){if(marks.some(h=>(h+a)%p===0))continue;let m=0n;for(let i=0;i<holes.length;i++)if((holes[i]+a)%p===0)m|=bit(i);if(m&&!opt.some(o=>o[1]===m))opt.push([a,m]);}banks.push([p,opt]);}
 const get=(i)=>banks.map(([p,options],j)=>options.filter(([a,m])=>m&bit(i)).map(([a,m])=>[j,a,m])).flat();
 const opts=holes.map((_,i)=>get(i));

 let nodes=0, min=Infinity, sols=[];
 function solve(rem,used,path=[]){nodes++;if(!rem){if(path.length<min){min=path.length;sols=[];}if(path.length===min)sols.push(path);return;}
  if(path.length>=min)return;

  let branch=null;
  for(let i=0;i<holes.length;i++)if(rem&bit(i)){const relevant=opts[i].filter(([j])=>!(used&bit(j)));if(!relevant.length){return null;}if(!branch||relevant.length<branch.length)branch=relevant;}
  const pop=m=>{let n=0;for(;m;m&=m-1n)n++;return n;};
  branch.sort((a,b)=>pop(b[2]&rem)-pop(a[2]&rem));
  for(const [j,a,m] of branch){solve(rem&~m,used|bit(j),[...path,[banks[j][0],a]]);}return null;
 }
 solve(U,0n);return {marks,holes,nodes,min,sols};
}
const word="765154515673";
if (guard(word,31).min!==Infinity) throw Error("31");
const r=guard(word,37);
if(r.min!==11)throw Error("guard size");
const phases=new Map();
for(const s of r.sols){
  s.sort((a,b)=>a[0]-b[0]);
  let n=1n,M=2n;
  for(const [p,a] of s){
    while(n%BigInt(p)!==BigInt(a))n+=M;
    M*=BigInt(p);
  }
  if(M!==7420738134810n
      || r.marks.some(h=>s.some(([p,a])=>(a+h)%p===0))
      || r.holes.some(h=>s.every(([p,a])=>(a+h)%p!==0)))throw Error("bad phase");
  phases.set(n,s);
}
const n=[...phases.keys()].reduce((a,b)=>a<b?a:b);
if(phases.size!==96||n!==10210625813n)throw Error("phase census");
console.log(phases.size,String(n),phases.get(n));

{
const p=[...phases.values()][0].map(([p])=>p), full=[...phases.values()].map(s=>s.map(([,a])=>a)), {marks,holes}=r,U=(1n<<BigInt(holes.length))-1n;
const bank=p.map(q=>new Map(Array.from({length:q},(_,a)=>a).filter(a=>marks.every(h=>(a+h)%q)).map(a=>[a,holes.reduce((z,h,i)=>(a+h)%q===0?z|(1n<<BigInt(i)):z,0n)])));
const key=a=>String.fromCharCode(...a),ids=new Map(),Q=[],labels=[],adj=[];
function add(a,g){const k=key(a);if(ids.has(k))return ids.get(k);const i=Q.length;ids.set(k,i);Q.push(a);labels.push(g);return i;}
add(full[0],0n);
for(let i=0;i<Q.length;i++){const s=Q[i],m=s.map((a,j)=>bank[j].get(a)),A=[];
 for(let j=0;j<m.length;j++){const n=U&~m.reduce((v,z,k)=>k===j?v:v|z,0n);
  for(const [a,b]of bank[j])if(a!==s[j]){const gap=n&~b;
   if((gap&(gap-1n))===0n)A.push(add(s.with(j,a),gap));}}
 adj.push(A);
}
const fs=full.map(a=>ids.get(key(a)));
const cc=new Int32Array(Q.length).fill(-1),counts=[];for(let i=0;i<Q.length;i++)if(cc[i]<0){const q=[i],c=counts.length;cc[i]=c;for(let j=0;j<q.length;j++)for(const a of adj[q[j]])if(cc[a]<0&&(!labels[a]||!labels[q[j]]||labels[a]===labels[q[j]])){cc[a]=c;q.push(a);}counts.push(q.length);}
const gs={};for(const u of fs)gs[cc[u]]=(gs[cc[u]]??0)+1;const singleton=Object.entries(gs).map(([c,n])=>[n,counts[c]]);
if(JSON.stringify(singleton)!==JSON.stringify([[28,1676],[2,174],[54,2908],[7,488],[5,212]]))throw Error("singleton graph");
console.log({n:Q.length,singleton});

}
{
const base=[...phases.values()][0].map(([p])=>p), full=[...phases.values()].map(s=>s.map(([,a])=>a)), {marks,holes}=r,U=(1n<<BigInt(holes.length))-1n;
const key=a=>String.fromCharCode(...a);
function test(q){
const p=[...base,q],bank=p.map(q=>Array.from({length:q},(_,a)=>a).filter(a=>marks.every(h=>(a+h)%q)).map(a=>[a,holes.reduce((z,h,i)=>(a+h)%q===0?z|(1n<<BigInt(i)):z,0n)]));
const lookup=bank.map(x=>new Map(x)),seen=new Set(),sizes=[],components=[];const ends=new Map(full.map((x,i)=>[key(x),i]));
for(const start of full){
 const s=[...start,bank.at(-1)[0][0]],k=key(s);if(seen.has(k))continue;const Q=[s],g=new Set();seen.add(k);
 for(let i=0;i<Q.length;i++){const x=Q[i],e=ends.get(key(x.slice(0,-1)));if(e!==undefined)g.add(e);const A=x.map((a,j)=>lookup[j].get(a)),P=[0n],S=new Array(A.length+1).fill(0n);for(let j=0;j<A.length;j++)P.push(P.at(-1)|A[j]);for(let j=A.length-1;j>=0;j--)S[j]=S[j+1]|A[j];for(let j=0;j<A.length;j++){
  const gap=U&~(P[j]|S[j+1]);for(const [a,m]of bank[j])if(a!==x[j]&&(gap&~m)===0n){const y=x.with(j,a),id=key(y);if(!seen.has(id)){seen.add(id);Q.push(y);}}
 }}
 sizes.push(Q.length);components.push(g.size);
}return {q,sizes,components};
}
const rows=[41,43,47,53].map(test);
const want=[[28,2,54,4,3,5],[28,2,54,7,5],[28,2,54,7,5],[28,2,54,7,5]];
for(let i=0;i<rows.length;i++)if(JSON.stringify(rows[i].components)!==JSON.stringify(want[i]))throw Error(JSON.stringify(rows));
console.log(rows);

}
~~~
