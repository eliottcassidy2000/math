function ok(p,msg){if(!p)throw Error(msg);}
function gcd(a,b){return b?gcd(b,a%b):a;}
function fac(n){let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v;}
function* parts(n,lo=1){if(!n){yield [];return;}for(let k=lo;k<=n;k++)for(const p of parts(n-k,k))yield [k,...p];}
function totals(n){let A=0n,S=0n;for(const p of parts(n)){
 let edges=p.reduce((s,l)=>s+Math.floor(l/2),0);
 for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)edges+=gcd(p[i],p[j]);
 const M={};let z=1n;for(const l of p){M[l]=(M[l]??0)+1;z*=BigInt(l*M[l]);}
 let term=(fac(n)/z)*(1n<<BigInt(edges));
 if(p.every(l=>l%2))A+=term;
 if(p.filter(l=>l===1).length<=1&&p.every(l=>l===1||l%4===2))S+=term;
 }ok(A%fac(n)===0n&&S%fac(n)===0n,"integrality");return [Number(A/fac(n)),Number(S/fac(n))];}
const expect=[[1,1],[1,1],[1,1],[2,2],[4,2],[12,8],[56,12],[456,88],[6880,176]];
for(let n=0;n<expect.length;n++)ok(String(totals(n))===String(expect[n]),"Burnside "+n);
function* perm(p){if(!p.length){yield [];return;}for(let i=0;i<p.length;i++)for(const q of perm(p.filter((_,j)=>i!==j)))yield[p[i],...q];}
const examples=[[2,4,9,19,7],[6,4,8,19,7]];
for(let k=0;k<examples.length;k++){
 const A=examples[k],V=A.map((_,i)=>i),P=[...perm(V)],arc=(i,j)=>A[i]>>j&1;
 const Aut=P.filter(p=>V.every(i=>V.every(j=>arc(i,j)===arc(p[i],p[j]))));
 const Anti=P.filter(p=>V.every(i=>V.every(j=>i===j||arc(i,j)!==arc(p[i],p[j]))));
 const Ps=P.filter(p=>p.slice(1).every((v,i)=>arc(p[i],v)));
 let blue=0;
 for(const p of Ps)if(Anti.some(s=>p.every((v,i)=>s[v]===p[4-i])))blue++;
 ok(Aut.length===1&&Anti.length===1&&Ps.length===9&&blue===(k===0?3:1),"blue boundary witness");
 const s=Anti[0],r=V.find(i=>s[i]===i),rep=V.filter(i=>i<s[i]);let fold=0;
 for(const a of [rep[0],s[rep[0]]])for(const b of [rep[1],s[rep[1]]]){
  if(arc(a,b)&&arc(b,r))fold++;if(arc(b,a)&&arc(a,r))fold++;
 }
 ok(fold===blue,"folded ending count");
}
ok(3*11-4*10===-7,"intersection");
ok((10-3)%7===0&&(11-4)%7===0,"level seven");
console.log("PASS: ordinary/signed Burnside, blue counts 3 and 1, and the index-seven lattice");
