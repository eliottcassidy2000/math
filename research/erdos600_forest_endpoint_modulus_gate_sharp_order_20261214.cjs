// Exhaustive tree audit and extremal matching-pair examples.
function audit(n,E){
 const nb=Array.from({length:n},()=>[]);for(const [u,v] of E){nb[u].push(v);nb[v].push(u);}
 let mask=0,cnt=-1;
 for(let m=0;m<(1<<E.length);m++){
  let t=0,b=0,ok=true;for(let i=0;i<E.length;i++)if(m>>i&1){let [a,c]=E[i];let kk=(1<<a)|(1<<c);if(b&kk){ok=false;break;}b|=kk;t++;}
  if(ok&&t>cnt){cnt=t;mask=m;}
 }
 const p=Array(n).fill(-1);E.forEach(([a,b],i)=>{if(mask>>i&1){p[a]=b;p[b]=a;}});
 return charges(nb,p);
}
function charges(nb,p){
 const f=v=>1-nb[p[v]].filter(j=>j!==v&&p[j]>=0).reduce((s,j)=>s+f(j),0);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const defects=p.flatMap((x,i)=>x<0?[1-nb[i].reduce((s,j)=>s+f(j),0)]:[]);
 return defects.reduce((s,v)=>gcd(s,Math.abs(v)),0);
}
function brute(n,E,m){
 const nb=Array.from({length:n},()=>[]);for(const [u,v] of E){nb[u].push(v);nb[v].push(u);}
 const z=Array(n).fill(0);
 for(let l=0;l<m**n;l++){
  let t=l;for(let i=0;i<n;i++){z[i]=t%m;t=Math.floor(t/m);}
  if(nb.every(row=>row.reduce((s,i)=>s+z[i],0)%m===1))return true;
 }return false;
}
function prufer(n,z){
 const a=Array.from({length:n-2},()=>{const t=z%n;z=Math.floor(z/n);return t;});
 const d=Array(n).fill(1);for(const v of a)d[v]++;if(d.some(v=>v>3))return null;
 const out=[];for(const v of a){const i=d.indexOf(1);out.push([i,v]);d[i]=0;d[v]--;}const i=d.indexOf(1);out.push([i,d.lastIndexOf(1)]);return out;
}
let trees=0,mod=0;
for(let n=2;n<=7;n++)for(let j=0;j<n**(n-2);j++){
 const E=prufer(n,j);if(!E)continue;
 const g=audit(n,E);if(g>=2&&6*g-5>n)throw Error("order bound");trees++;
 if(n<=6)for(let m=2;m<=3;m++){if(brute(n,E,m)!==(g%m===0))throw Error("modular clearance");mod++;}
}
for(let g=2;g<=150;g++){
 const nb=[[]],p=[-1];const edge=(i,j)=>{nb[i].push(j);nb[j].push(i);};
 function pair(parent){const a=nb.length,b=a+1;nb.push([],[]);p.push(b,a);edge(parent,a);edge(a,b);return b;}
 let parent=0;for(let i=0;i<g-1;i++){const b=pair(parent);parent=pair(b);pair(b);}
 if(nb.length!==6*g-5||charges(nb,p)!==g)throw Error("sharp construction");
}
console.log({trees,mod,explicit:149});