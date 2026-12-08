// Node.js. Exact clock, address-graph, and guard controls.
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));};
const mod=(n,q)=>(n%q+q)%q;
const step=(x,q,e)=>mod((e?3*x+1:x)*((q+1)/2),q);
function pp(x,q,e,k){for(let i=0;i<k;i++)x=step(x,q,e);return x}
for(let x=0;x<19;x++)eq([pp(x,19,0,6),pp(x,19,1,6)],[11*x%19,x]);
for(let x=0;x<361;x++)eq(pp(x,361,1,6),mod(x+95*(x+1),361));
for(let q of [5,7,19,665])for(let x=0;x<q;x++)eq(pp(x,q,1,6),x);
for(let x=0;x<7;x++)eq(pp(x,7,0,6),x);
let D=Array.from({length:7},()=>Array.from({length:7},()=>Array(19).fill(0)));
D[0][0][0]=1;
for(let a=0;a<=6;a++)for(let b=0;b<=6;b++)for(let x=0;x<19;x++){
 if(a<6)D[a+1][b][step(x,19,0)]+=D[a][b][x];
 if(b<6)D[a][b+1][step(x,19,1)]+=D[a][b][x];
}
eq([1,2,3,4,5,6].map(d=>D[d][d].filter(Boolean).length),[2,6,16,19,19,19]);
eq(D[6][6].reduce((a,b)=>a+b,0),924);

const U=[1,7,8,11,12,18],S=new Set([...U,...U.map(x=>2*x%19)]);
function lists(bad,steps=S){
 const E=new Set(bad.map(([x,y])=>19*x+y));const I=[];
 function gen(k,A){(I[A.length]??=[]).push(A);
  for(let x=k;x<19;x++)if(A.every(y=>!steps.has(x-y)||E.has(19*y+x)))gen(x+1,[...A,x]);
 }gen(0,[]);
 return I;
}
const C7=[[0,4,10],[1,5,11],[2,6,12],[3,7,16],[8,14,18],[9,15],[13,17]];
const C6=[[0,1,10,14],[2,11,15],[3,7,13],[4,8,17],[5,9,18],[6,12,16]];
const C5=[[0,2,4,6],[1,3,5,7],[8,11,13,17],[9,12,15,18],[10,14,16]];
function ok(A,bad,steps=S){
 const L=lists(bad,steps).flat().map(x=>x.join()); 
 eq([...A.flat()].sort((x,y)=>x-y),[...Array(19).keys()]);
 if(!A.every(g=>L.includes(g.join())))throw Error(A);
}
eq(lists([]).map(x=>x.length),[1,19,57,38]);
eq(lists([[0,1]]).map(x=>x.length),[1,19,58,39]);
eq(lists([[0,1],[0,14]]).map(x=>x.length),[1,19,59,42,2]);
eq(lists([[0,1],[0,14]])[4],[[0,1,10,14],[0,4,10,14]]);
ok(C7,[[0,1]]);ok(C6,[[0,1],[0,14]]);
eq(lists([],new Set(U)).length-1,4); ok(C5,[],new Set(U));
function paley(p){let q=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));return Array.from({length:p},(_,x)=>Array.from({length:p},(_,y)=>q.has(mod(y-x,p))?1:0));}
function trans(A,S){return !S.length||S.some(x=>S.every(y=>x===y||A[x][y])&&trans(A,S.filter(y=>x!==y)))}
const P7=paley(7);
for(let x=0;x<7;x++)eq(trans(P7,[...Array(7).keys()].filter(y=>P7[x][y])),false);
const P19=paley(19), out=[...Array(19).keys()].filter(y=>P19[0][y]);
for(let mask=0;mask<1<<9;mask++){
 const T=out.filter((_,i)=>mask>>i&1);
 if(T.length===5)eq(trans(P19,T),false);
}
for(const T of [[0,1,3,4,9],[2,5,10,12,16],[6,8,15,17],[7,11,13,14,18]])eq(trans(P19,T),true);
console.log("19-clock and six/seven gates verified.");
