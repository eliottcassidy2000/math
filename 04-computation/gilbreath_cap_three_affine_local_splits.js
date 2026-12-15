// Node: exact screened [0,3] cones with fixed seed parities.
const assert=require("node:assert/strict");
function solve(seed,S,pairs=[]){
 let result=new Set(), leaves=0, branches=0, seeds=0, n=seed.length;
 const nb=x=>x.toString(2).length;
 function red(x,M){while(x>>1n){let k=nb(x);if(!M.has(k))break;x^=M.get(k);}return x;}
 function put(M,x,v){let y=red(x^BigInt(v),M);if(y===1n)return false;if(y)M.set(nb(y),y);return true;}
 function choose(M,x,act){branches++;for(let v=0;v<2;v++){let N=new Map(M);if(put(N,x,v))act(N,v);}}
 let b=seed.map(s=>s[0]%2), v=seed.map((s,i)=>s.length===1?BigInt(s[0]>>1):1n<<BigInt(i+1));
 function rows(b,v,M,depth){
   if(b.length===1){const x=red(v[0],M);leaves++;seeds+=2**(seed.filter(s=>s.length===2).length-M.size);
      if(x>>1n){result.add(b[0]);result.add(b[0]+2);}else result.add(b[0]+2*Number(x));return;}
   const p=b.slice(1).map((x,i)=>x^b[i]);
   function scan(i,vs,M){
      if(i===p.length){rows(p,vs,M,depth+1);return;}
      function go(N,z){const A=S[depth]?.[i]??[0,1,2,3];const z0=A.includes(p[i]),z1=A.includes(p[i]+2);
       if(!(z0||z1))return;
       if(z0&&z1)scan(i+1,vs.concat(z),N);
       else{let T=new Map(N);if(put(T,z,z1))scan(i+1,vs.concat(z),T);}}
      let x=red(v[i],M),y=red(v[i+1],M);
      if(!p[i]){go(M,x^y);return;}
      const o=b[i]?x:y,e=b[i]?y:x;
      if(o===0n||e===1n||o===e)go(M,0n);
      else if(o===1n)go(M,e^1n);
      else if(e===0n||o===(e^1n))go(M,o);
      else choose(M,o,(N,v)=>go(N,v?(e^1n):0n));
   }
   scan(0,[],M);
 }
 function edge(i,M){
   if(i+1>=n){rows(b,v,M,0);return;}
   let allowed=[];
   for(let x of seed[i])for(let y of seed[i+1])if(!pairs[i]||pairs[i].some(([xx,yy])=>xx===x&&yy===y))allowed.push([x>>1,y>>1]);
   if(!allowed.length)return;
   if(seed[i].length*seed[i+1].length===allowed.length){edge(i+1,M);return;}
   if(allowed.length===3){
     const [a,z]=[[0,0],[0,1],[1,0],[1,1]].find(w=>!allowed.some(q=>w[0]===q[0]&&w[1]===q[1]));
     choose(M,v[i],(N,x)=>{if(x!==a||put(N,v[i+1],1-z))edge(i+1,N);});return;
   }
   let N=new Map(M);
   for(const [a,z] of [[1,0],[0,1],[1,1]]){
     const W=new Set(allowed.map(([x,y])=>(a*x)^(z*y)));
     if(W.size===1&&!put(N,(a?v[i]:0n)^(z?v[i+1]:0n),[...W][0]))return;}
   edge(i+1,N);
 }
 edge(0,new Map());return {support:[...result].sort(),leaves,branches,seeds};
}
function brute(seed,S,P){const out=new Set();let count=0;
 function rec(A){let i=A.length;if(i<seed.length){for(const a of seed[i])if(i===0||!P[i-1]||P[i-1].some(([x,y])=>x===A[i-1]&&y===a))rec(A.concat(a));return;}
 for(let d=0;A.length>1;d++){A=A.slice(1).map((a,i)=>Math.abs(a-A[i]));if(A.some((a,i)=>!(S[d]?.[i]??[0,1,2,3]).includes(a)))return;}out.add(A[0]);count++;
 }rec([]);return {support:[...out].sort(),count};}
let r=384277,rand=n=>((r=(Math.imul(r,1664525)+1013904223)>>>0)>>>8)%n;
let tests=0,withBranches=0;
for(let k=0;k<12000;k++){
 let n=2+rand(9),b=Array.from({length:n},()=>rand(2));
 let seed=b.map(x=>k%2===0&&x?[1]:rand(4)?[x,x+2]:[x+2*rand(2)]);
 let P=seed.slice(1).map((s,i)=>seed[i].flatMap(x=>s.map(y=>[x,y])).filter(()=>rand(4)>0));
 let S=[],row=b;
 while(row.length>1){row=row.slice(1).map((x,i)=>x^row[i]);
 S.push(row.map(x=>rand(5)?[x,x+2]:[x+2*rand(2)]));}
 const a=solve(seed,S,P),c=brute(seed,S,P);
 assert.deepEqual(a.support,c.support);assert.equal(a.seeds,c.count);
 tests++;if(a.branches)withBranches++;
}
console.log({tests,withBranches});