// Standalone Node.js replay. No dependencies.
function replay(){
function group(ns){
 const A=[[]];while(A.length&&A[0].length<ns.length){let a=A.splice(0);for(const z of a)for(let i=0;i<ns[z.length];i++)A.push([...z,i]);}
 const I=new Map(A.map((a,i)=>[String(a),i])),n=A.length;
 const plus=A.map(a=>A.map(b=>I.get(String(a.map((v,j)=>(v+b[j])%ns[j])))));
 const neg=A.map((a,i)=>plus[i].indexOf(0)),double=A.map((_,i)=>plus[i][i]);
 return {n,plus,neg,double};
}
function check(ns,gen){
 const {n,plus,neg,double}=group(ns),B=[...new Set(double)],D=gen===null?B:gen.map(x=>B[x]);
 let H=new Set([0]);for(const g of D)for(const i of H)H.add(plus[i][g]);H=[...H];
 const d=Math.log2(H.length);if(!Number.isInteger(d))throw Error("odd subgroup");
 const twice=new Set(H.map(i=>double[i]));
 const mask=L=>L.reduce((u,i)=>u|(1n<<BigInt(i)),0n);
 const cosets=new Map();
 for(let a=0;a<n;a++){
  const F=mask(H.map(b=>plus[a][b])); if(!cosets.has(F))cosets.set(F,{a,want:H.length===1&&a===0?0:d+(H.includes(double[a])&&!twice.has(double[a])?0:1),got:Infinity});
 }
 const rep=neg.map((b,a)=>a<=b?a:-1).filter(x=>x>=0);
 let visits=0;
 function walk(k,i,T){
  visits++;
  const z=mask(T);
  for(const [c,v] of cosets)if(v.got>k&&(c&z)===c)v.got=k;
  if(k===d+1)return;
  for(let j=i;j<rep.length;j++){let a=rep[j];walk(k+1,j,[...new Set(T.flatMap(b=>[plus[a][b],plus[neg[a]][b]]))]);}
 }
 walk(0,0,[0]);
 for(const q of cosets.values())if(q.want!==q.got)throw Error(JSON.stringify({ns,gen,q}));
 return {ns,gen,H:H.length,cosets:cosets.size,visits};
}
function has(n,a,b,c){
 const D=4*a*c-b*b;for(let v=0;D*v*v<=4*a*n;v++){
  const z=4*a*n-D*v*v,w=Math.floor(Math.sqrt(z));
  if(w*w===z&&((w-b*v)%(2*a)===0||(-w-b*v)%(2*a)===0))return true;
 }return false;
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const examples=[];
for(const y of [100,1000,10000,100000]){
 let o=y+1;while(!prime(o)||(!has(o,3,2,14)&&!has(o,6,2,7)))o++;
 let e=y+1;while(!prime(e)||!has(e,5,4,9))e++;
 const odd=o*e,even=o*o*e;
 if(![[3,2,14],[6,2,7]].every(q=>has(odd,...q)))throw Error([y,odd]);
 if(![[1,0,41],[2,2,21],[5,4,9]].every(q=>has(even,...q)))throw Error([y,even]);
 examples.push({y,o,e,odd,even,oddExact:odd<y**3,evenExact:even<y**4});
}
const checks=[check([2],null),check([4],null),check([8],null),check([16],null),check([4,4],null),check([8,4],null),check([4,4,4],null),check([8,4],[1]),check([4,2,3],[]),check([8,3],[6])];
return {checks,examples};
}
console.log(JSON.stringify(replay(),null,2));
