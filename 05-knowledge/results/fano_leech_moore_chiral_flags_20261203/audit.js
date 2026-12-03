'use strict';
const eq=require('node:assert/strict');
function permutations(a){return !a.length?[[]]:a.flatMap((x,i)=>permutations(a.slice(0,i).concat(a.slice(i+1))).map(p=>[x,...p]));}
const perms=permutations([0,1,2,3,4]);
const pairs=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)pairs.push((1<<a)|(1<<b));
const pent=new Set();
function dfs(vs){if(vs.length===5){if(!(pairs[vs[0]]&pairs[vs[4]]))pent.add(vs.reduce((x,v)=>x|1<<v,0));return;}
 for(let i=vs.length?vs[0]+1:0;i<10;i++)
   if(!vs.includes(i)&&(!vs.length||!(pairs[i]&pairs[vs.at(-1)])))dfs(vs.concat(i));
}
dfs([]);eq.equal(pent.size,12);
const parity=p=>p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>x>y).length,0)&1;
function act(mask,p){let out=0;for(let j=0;j<10;j++)if(mask>>j&1){let u=0;for(let k=0;k<5;k++)if(pairs[j]>>k&1)u|=1<<p[k];out|=1<<pairs.indexOf(u);}return out;}
const start=[...pent][0], A=new Set(perms.filter(p=>!parity(p)).map(p=>act(start,p)));
eq.equal(A.size,6);for(let x of A){eq.ok(pent.has(1023^x));eq.ok(!A.has(1023^x));}
eq.equal(new Set(perms.map(p=>act(start,p))).size,12);

function allMatch(S){if(!S.length)return [[]];const [x,...R]=S;return R.flatMap((y,k)=>x>>1===y>>1?[]:allMatch(R.slice(0,k).concat(R.slice(k+1))).map(t=>[[x,y],...t]));}
function canon(M,even){
 let best;
 for(const p of perms)for(let mask=0;mask<(even?1:32);mask++){
  const f=x=>2*p[x>>1]+((x&1)^(mask>>(x>>1)&1));
  const k=M.map(e=>e.map(f).sort((a,b)=>a-b).join('')).sort().join(',');
  if(best===undefined||k<best)best=k;
 }
 return best;
}
function parts(M){
 const adj=Array.from({length:5},()=>new Set());
 for(let [a,b] of M){a>>=1;b>>=1;adj[a].add(b);adj[b].add(a);}
 const seen=new Set(),sizes=[];
 for(let i=0;i<5;i++)if(adj[i].size&&!seen.has(i)){
  const q=[i];seen.add(i);for(let j of q)for(let k of adj[j])if(!seen.has(k)){q.push(k);seen.add(k);}
  sizes.push(q.length);
 }
 return sizes.sort((x,y)=>x-y).join('+')||'empty';
}
let notes=new Map();
for(let S=0;S<32;S++){
 const sockets=[];for(let i=0;i<5;i++)if(S>>i&1)sockets.push(2*i,2*i+1);
 for(let M of allMatch(sockets)){
  let k=parts(M);
  if(!notes.has(k))notes.set(k,{fixed:0,coarse:0,even:new Set(),full:new Set()});
  let o=notes.get(k);o.fixed++;o.coarse+=6**(sockets.length/2);o.even.add(canon(M,true));o.full.add(canon(M,false));
 }
}
const counts=['empty','2','3','2+2','4','2+3','5'].map(k=>{let o=notes.get(k);return [k,o.fixed,o.coarse,7776*o.fixed,o.full.size,o.even.size]});
eq.deepEqual(counts.map(row=>row[1]),[1,20,80,60,240,160,384]);
eq.deepEqual(counts.map(row=>row[4]),[1,1,1,1,1,1,1]);
eq.deepEqual(counts.map(row=>row[5]),[1,2,2,3,4,4,4]);

const bases=[];
for(let p=1;p<8;p++)for(let q=1;q<8;q++)for(let s=1;s<8;s++)if(p!==q&&![p,q,p^q].includes(s))bases.push([p,q,s]);
eq.equal(bases.length,168);eq.equal(bases.filter(v=>v[0]===1).length,24);
const lines=[];
for(let mask=1;mask<128;mask++){
 const p=[1,2,3,4,5,6,7].filter(x=>mask>>(x-1)&1);
 if(p.length===3&&!(p[0]^p[1]^p[2]))lines.push(p);
}
eq.equal(lines.length,7);
for(let p=1;p<8;p++){
 const non=lines.filter(a=>!a.includes(p));
 let flags=non.flatMap((a,i)=>a.map(q=>[i,non.findIndex((b,j)=>j!==i&&b.includes(q))]));
 eq.equal(non.length,4);eq.equal(new Set(flags.map(String)).size,12);
}
const tri=[3,5,7,9,11,13,15,17,19,21].map(t=>{let d=(t*t+3)/4;return [t,(t*t-1)/2,(t*t+1)/2,d,d*(d-2)%t];});
eq.deepEqual(tri.slice(-3).map(x=>x.slice(-2)),[[73,15],[91,5],[111,3]]);
const O=x=>x*(2*x*x+1)/3,L=340000,mask=(1n<<BigInt(L+1))-1n;
let a=1n,miss=[];
for(let j=1;j<=7;j++){
 let old=a;for(let i=1;O(i)<=L;i++)a|=old<<BigInt(O(i));a&=mask;
 if(j>=5){let s=a.toString(2).padStart(L+1,'0'),E=[];for(let i=1;i<=L;i++)if(s[L-i]==='0')E.push(i);miss.push(E);}
}
const seven=[17,35,55,61,73,79,80,200,206,213,225,309];
const six=miss[0].filter(x=>!miss[1].includes(x)),res=Array(7).fill(0);
for(let x of six)res[x%7]++;
eq.deepEqual([miss[0].length,six.length,six.at(-1),miss[2].length],[180,168,11579,0]);
eq.deepEqual(miss[1],seven);eq.deepEqual(res,[32,20,26,19,24,22,25]);
console.log(JSON.stringify({counts,tri,sixResidues:res,seven},null,2));
const qr=new Set([1,2,4]),arc=(i,j)=>qr.has((j-i+7)%7);
const ps=permutations([0,1,2,3,4,5,6]);
eq.equal(ps.filter(p=>p.every((a,i)=>p.every((b,j)=>arc(i,j)===arc(a,b)))).length,21);
eq.equal(ps.filter(p=>p.slice(1).every((x,i)=>arc(p[i],x))).length,189);
