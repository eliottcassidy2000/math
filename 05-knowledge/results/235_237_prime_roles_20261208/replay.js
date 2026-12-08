"use strict";
const check=(v,msg)=>{if(!v)throw Error(msg)};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const R=n=>Array.from({length:n},(_,i)=>i);
const mod=(a,n)=>(a%n+n)%n;
const key=x=>[...x].sort((a,b)=>a-b).join(",");
const trans=(p,L)=>R(p).map(i=>L.map(x=>mod(x+i,p)));
function perms(n,visit,P=[],left=R(n)){
 if(!left.length){visit(P);return}
 for(const x of left)perms(n,visit,[...P,x],left.filter(y=>x!==y));
}
const profile={};
for(const [p,D] of [[5,[1,2]],[7,[1,2,4]]]){
 const arc=(a,b)=>D.includes(mod(b-a,p)), triangles=[], words=[];
 const A=p===7?trans(7,[0,1,3]):[], F=new Set(A.map(key));
 let aut=0,anti=0,evenAnti=0,evenAut=0,normalizer=0,oddFano=0,fano=0;
 perms(p,P=>{
  if(P.slice(1).every((x,i)=>arc(P[i],x)))words.push(P);
  const same=R(p).every(a=>R(p).every(b=>arc(a,b)===arc(P[a],P[b])));
  const rev=R(p).every(a=>R(p).every(b=>arc(a,b)===arc(P[b],P[a])));
  const odd=P.flatMap((x,i)=>P.slice(i+1).filter(y=>x>y)).length%2;
  if(same){aut++;if(!odd)evenAut++}
  if(rev){anti++;if(!odd)evenAnti++}
  const g=p===7?A.every(l=>F.has(key(l.map(x=>P[x])))):!odd;
  if(g&&p===7){fano++;oddFano+=odd}
  if(g&&R(p).every(x=>mod(P[(x+1)%p]-P[x],p)===mod(P[1]-P[0],p)))normalizer++;
 });
 for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)for(let c=b+1;c<p;c++){
  if(arc(a,b)===arc(b,c)&&arc(a,b)===arc(c,a))triangles.push([a,b,c]);
 }
 const open=w=>!arc(w.at(-1),w[0]), inter=(a,b)=>a.filter(x=>b.includes(x)).length;
 const fibers=D.map(d=>{
  const w=words.filter(w=>w[0]===0&&w[1]===d);
  return [d,triangles.filter(t=>t.includes(0)&&t.includes(d)).length,w.length,w.filter(open).length];
 });
 if(p===5){
  check(eq(fibers,[[1,1,1,0],[2,2,2,1]]),"five arc fibers");
  check(triangles.length===5&&triangles.every(a=>triangles.filter(b=>inter(a,b)===1).length===2),"five overlap cycle");
  check(eq([aut,anti,evenAut,evenAnti,normalizer],[5,5,5,5,10]),"five symmetry");
 }else{
  const B=trans(7,[0,-1,-3]), counts=L=>new Set(L.flatMap(t=>t.map((a,i)=>key([a,t[(i+1)%3]])))).size;
  check(eq([...A,...B].map(key).sort(),triangles.map(key).sort()),"exactly two displayed line systems make the cyclic-triple support");
  check(counts(A)===21&&counts(B)===21,"both Steiner");
  const N=B.flatMap((b,i)=>inter(A[0],b)===2?[i]:[]);
  check(eq(N,[1,3,4])&&new Set(N.flatMap(a=>N.filter(b=>b!==a).map(b=>mod(a-b,7)))).size===6,"Heawood difference set");
  check(eq([aut,anti,evenAut,evenAnti,fano,oddFano,normalizer],[21,21,21,0,168,0,21]),"seven symmetry");
  check(eq(fibers,D.map(d=>[d,2,9,1])),"seven arc fibers");
 }
 profile[p]={H:words.length,open:words.filter(open).length,cycles:words.filter(w=>!open(w)).length/p,aut,anti,evenAnti,normalizer,fibers};
}
check(eq([profile[5].H,profile[5].open,profile[5].cycles,profile[7].H,profile[7].open,profile[7].cycles],[15,5,2,189,21,24]),"global totals");
console.log(JSON.stringify(profile,null,2));
