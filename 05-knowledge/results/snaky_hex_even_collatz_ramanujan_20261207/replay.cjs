const S=[[0,0],[1,0],[2,0],[3,0],[3,1],[4,1]];
const square=(p)=>{let [x,y]=p;return [[x,y],[-x,y],[x,-y],[-x,-y],[y,x],[-y,x],[y,-x],[-y,-x]];};
const hrot=([x,y])=>[-y,x+y], hflip=([x,y])=>[y,x];
const hex=p=>{let r=[],q=p;for(let i=0;i<6;i++){r.push(q,hflip(q));q=hrot(q);}return r;};
const key=(p)=>p.join(",");
const cmp=(a,b)=>a[0]-b[0]||a[1]-b[1];
const dir=(A,i,G)=>A.map(p=>G(p)[i]);
const shift=(A,x,y)=>A.map(([a,b])=>[a+x,b+y]);
const norm=A=>shift(A,-Math.min(...A.map(p=>p[0])),-Math.min(...A.map(p=>p[1]))).sort(cmp).map(key).join(";");
const cn=(A,G)=>G([0,0]).map((_,i)=>norm(dir(A,i,G))).sort()[0];
const parse=s=>s.split(";").map(v=>v.split(",").map(Number));
function forks(G){
 const Or=[...new Set(G([0,0]).map((_,i)=>norm(dir(S,i,G))))].map(parse);
 const seed=S.slice(), out=new Set(),fives=new Set();
 function hits(P){let set=new Set(P.map(key)),win=new Set(),full=false,placements=new Set();for(let a of P)for(let o of Or)for(let b of o){let q=shift(o,a[0]-b[0],a[1]-b[1]),m=q.filter(x=>!set.has(key(x)));if(m.length===0)full=true;if(m.length===1){win.add(key(m[0]));placements.add(q.sort(cmp).map(key).join(";"));}}return {full,win:[...win].sort(),placements:placements.size};}
 for(let a of seed)for(let o of Or)for(let b of o){let q=shift(o,a[0]-b[0],a[1]-b[1]);for(let i=0;i<6;i++)for(let j=0;j<6;j++){let u=new Set([...seed.filter((_,k)=>k!==i),...q.filter((_,k)=>k!==j)].map(key));if(u.has(key(seed[i]))||u.has(key(q[j]))||key(seed[i])===key(q[j]))continue;
 if(u.size===6)out.add(cn([...u].map(x=>x.split(",").map(Number)),G));
 if(u.size===5)fives.add(cn([...u].map(x=>x.split(",").map(Number)),G));}}
 let rows=[];for(let s of out){let A=parse(s),h=hits(A);let min=A.every((_,i)=>hits(A.filter((_,j)=>i!==j)).win.length<2);rows.push({s,min,...h});}
 rows.sort((a,b)=>a.s.localeCompare(b.s));
 return {targetOrient:Or.length,fives:[...fives].sort(),rows};}
function native(G){
const O=G([0,0]).map((_,i)=>dir(S,i,G)),p=new Map();
for(let o of O)for(let a of S)for(let b of o){let e=shift(o,a[0]-b[0],a[1]-b[1]);let l=e.filter(x=>S.some(v=>key(v)===key(x))).length;if(l===4)p.set(e.slice().sort(cmp).map(key).join(";"),e);}
const g=new Map(),contexts=new Set(),types=forks(G);for(let e of p.values()){
 const common=S.filter(x=>e.some(v=>key(v)===key(x))), X=S.filter(x=>!e.some(v=>key(v)===key(x))),Y=e.filter(x=>!S.some(v=>key(v)===key(x)));
 let q=X.flatMap(x=>Y.map(y=>cn([...common,x,y],G)));contexts.add(q.slice().sort().join("|"));let [a,b,c,d]=q;
 for(let [x,y] of [[a,b],[a,c],[b,d],[c,d]]){if(!g.has(x))g.set(x,new Set());if(!g.has(y))g.set(y,new Set());g.get(x).add(y);g.get(y).add(x);}
}
const root=types.rows.find(x=>x.win.length===4).s, comps=[],v=new Set();
for(let a of g.keys())if(!v.has(a)){let q=[a];v.add(a);for(let j=0;j<q.length;j++)for(let x of g.get(q[j]))if(!v.has(x)){v.add(x);q.push(x);}
 comps.push({root:q.includes(root),n:q.length,edges:q.reduce((s,x)=>s+g.get(x).size,0)/2,deg:q.map(x=>g.get(x).size).sort((a,b)=>a-b)});}
let w=new Map([...g.keys()].map(x=>[x,BigInt(x===root)])),vals=[];for(let t=0;t<=12;t++){vals.push(String(w.get(root)));w=new Map([...g].map(([x,y])=>[x,[...y].reduce((s,i)=>s+w.get(i),0n)]));}
return {partners:p.size,ctx:contexts.size,rootDeg:g.get(root).size,comps,vals,g:[...g].map(([x,y])=>[x,[...y]])};}
console.log([square,hex,([x,y])=>[[x,y],[-x,-y],[y,x],[-y,-x]],([x,y])=>[[x,y],[-x,y],[x,-y],[-x,-y]],([x,y])=>[[x,y],[-x,-y]]].map(G=>{const f=forks(G),{g,...v}=native(G);return [f.targetOrient,f.rows.length,f.rows.filter(x=>x.win.length===4).length,v];}));
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;}
function count(m,k){let z=0n;function rec(i,a,b,h){if(i===k){let g=gcd(h-a,m);if(b%g===0n)z+=g;return;}rec(i+1,a,b,h*2n);rec(i+1,a*3n,3n*b+h,h*2n);}rec(0,1n,0n,1n);return String(z);}
const N=293318625600n,m=N/64n;
console.log([19n,m,m/19n].map(q=>[1,2,3,6,18,19].map(k=>count(q,k))));
console.log([m/19n,m,m*19n].map(q=>{let d=gcd(1805n,q);return String(5320n%d===0n?d:0n);}));
function evenOddCycles(include19){
 let D=[[1,1]],F=[[5,2],[7,2],[11,1],[13,1],[17,1],...(include19?[[19,1]]:[])];
 for(let [p,e] of F)D=D.flatMap(([a,b])=>Array.from({length:e+1},(_,j)=>[a*p**j,b*(j?(p-1)*p**(j-1):1)]));
 function ord(n,phi){if(n===1)return 1;let r=phi,z=phi;function pow(e){let a=1,x=3%n;while(e){if(e%2)a=a*x%n;x=x*x%n;e=Math.floor(e/2);}return a;}
 for(let d=2;d*d<=z;d++)if(z%d===0){while(z%d===0)z/=d;while(r%d===0&&pow(r/d)===1)r/=d;}if(z>1)while(r%z===0&&pow(r/z)===1)r/=z;return r;}
 let a=[0,0];for(let [d,t] of D){let o=ord(d,t);a[o%2]+=t/o;}return a;
}
console.log(evenOddCycles(true),evenOddCycles(false));