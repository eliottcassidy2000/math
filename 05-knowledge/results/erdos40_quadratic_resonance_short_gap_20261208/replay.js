// Exact integer replay of a same-radius, same-residue window.
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const norm=([a,b])=>a*a+b*b;
const mod=(a,m)=>(a%m+m)%m;
const ok=(t,s)=>{if(!t)throw Error(s);};
const fs=[[2,1],[3,2],[4,1],[5,2],[6,1],[5,4],[7,2],[6,5],[8,3],[8,5],[9,4],[10,1]];
// Norms: 5,13,17,29,37,41,53,61,73,89,97,101. Verify them and the product choices.
const p=fs.map(norm);ok(new Set(p).size===fs.length&&p.every(v=>{for(let d=2;d*d<=v;d++)if(v%d===0)return false;return true;}),'prime factors');
let z=[[1,0]];for(const [a,b] of fs)z=z.flatMap(w=>[mul(w,[a,b]),mul(w,[a,-b])]);
ok(new Set(z.map(w=>w.join(','))).size===z.length,'injectivity');
const m=6,b=1,R=Math.hypot(...z[0]),X=Math.ceil(80*R),width=.4,group=new Map();
for(const [u,v] of z){
 let theta=Math.atan2(v,u),bin=Math.floor(theta/.03),key=bin+':'+mod(u,m)+':'+mod(v,m);
 if(!group.has(key))group.set(key,[]);group.get(key).push([u,v]);
}
const [key,large]=[...group].sort((a,b)=>b[1].length-a[1].length)[0];
const [bin,rx,ry]=key.split(':').map(Number);
let targetResidue=null;
for(let a=0;a<m;a++)for(let c=0;c<m;c++){
 let [u,v]=mul([a,c],[rx,ry]);if(mod(u,m)===b&&mod(v,m)===b)targetResidue=[a,c];
}
ok(targetResidue,'unit residue');
const rot=(bin+.5)*.03, D=(m*(1+width/2)*X+b)/R;
const approx=[D*(Math.cos(rot)+Math.sin(rot)),D*(Math.cos(rot)-Math.sin(rot))];
const mult=approx.map((x,i)=>targetResidue[i]+m*Math.round((x-targetResidue[i])/m)).map(BigInt);
let sum=null;const pairs=new Set();
for(const z of large){
 const [u,v]=mul(mult,z.map(BigInt));
 ok((u-1n)%6n===0n&&(v-1n)%6n===0n,'wrong residue');
 const j=(u-1n)/6n,k=(v-1n)/6n;
 ok(j>=BigInt(X)&&k>=BigInt(X)&&j<=BigInt(Math.floor((1+width)*X))&&k<=BigInt(Math.floor((1+width)*X)),'outside window');
 // Test a_n=3n^2+n, whose quadratic identity is (6n+1)^2=12a_n+1.
 const value=u*u+v*v;
 if(sum===null)sum=(value-2n)/12n;else ok((value-2n)/12n===sum,'wrong sum');
 pairs.add(j<k?j+':'+k:k+':'+j);
}
ok(pairs.size>=8,'too few pairs found');
console.log({window:[X,Math.floor((1+width)*X)],sum:sum.toString(),distinctPairs:pairs.size});