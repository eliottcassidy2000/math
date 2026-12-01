
const sigma=n=>{let s=0;for(let i=1;i*i<=n;i++)if(n%i===0)s+=i+(i*i!==n?n/i:0);return s;};
const isprime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};

const edges=[];for(let u=1;u<=7;u++)for(let v=u+1;v<=7;v++)edges.push([u,v]);
const edge=(u,v)=>1<<edges.findIndex(([x,y])=>Math.min(u,v)===x&&Math.max(u,v)===y);
const cs=[];
for(let a=1;a<=7;a++)for(let b=a+1;b<=7;b++){
 const w=[0,a,b,a^b],x=[1,2,3,4,5,6,7].find(v=>!w.includes(v));
 const cycle=[x,x^a,x^a^b,x^b];
 cs.push(cycle.reduce((m,v,i)=>m|edge(v,cycle[(i+1)%4]),0));
}
function hit(){
 const seen=new Set();
 function go(m,k){
  if(seen.has(m))return;seen.add(m);
  const cy=cs.find(c=>!(m&c));
  if(!cy)return m;
  if(!k)return;
  for(let x=cy;x;x&=x-1){const next=go(m|(x&-x),k-1);if(next!==undefined)return next;}
 }
 for(let k=0;k<=12;k++){
  seen.clear();const m=go(0,k);
  if(m!==undefined)return [k,edges.filter((_,i)=>m>>i&1)];
 }
}

const ok=x=>{if(!x)throw Error("check failed");};
const sum=a=>a.reduce((t,x)=>t+x,0);
const weights=[1,3,5,7,9,13,21], m=[4,3,3,1,2,1,1];
const weighted=a=>sum(a.map((x,i)=>x*m[i]));
const corrected=[2,...weights.slice(1)];
ok(weighted(weights)===87&&sum(weights)===59&&weighted(corrected)===91&&sum(corrected)===60);
const s=n=>sigma(n)-n, f=n=>s(n)-2;
ok(s(28)===28&&f(20)===20&&f(174)===184&&f(184)===174&&f(118)===60);
ok(sigma(174)===360&&sigma(184)===360);
const early=[];
for(let n=1;n<=174;n++){const m=f(n);if(m>n&&f(m)===n)early.push([n,m]);}
ok(JSON.stringify(early)==="[[174,184]]");
let shell=[];
for(let t=0;t<=5;t++){
 const p=5*t+4,q=4*t+3;if(isprime(p)&&isprime(q))shell.push([6*p,8*q,12-2*t]);
}
ok(JSON.stringify(shell)==="[[174,184,2]]");
for(const a of [1,2,3,4,5,6,7]){
 const n=5*2**a;
 ok(s(n)-1===7*(2**a-1)&&s(n)-n===2**(a+1)-6);
}
const repair=hit();
ok(new Set(cs).size===21&&repair[0]===7);
const ring=[1,3,5,4,7,2,6], repaired=ring.reduce((m,v,i)=>m|edge(v,ring[(i+1)%7]),0);
ok(cs.every(c=>c&repaired));
const flags=new Set(edges.map(([u,v])=>[u^v,[u,v,u^v].sort((a,b)=>a-b).join("")].join("/")));
ok(flags.size===21);

console.log('Verified torsion sums, shifted aliquot pair and Fano repair certificate.');
