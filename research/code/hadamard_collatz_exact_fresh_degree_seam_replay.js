// Exact small-seam path census, no interior zero and no idle at a zero.
function seams(g,B) {
 const K=g+B, q=[[0,g,0n]], out=new Map();
 const pow=i=>1n<<BigInt(K-i);
 for(let i=0;i<q.length;i++){
  const [a,b,c]=q[i];
  if(i&&c===0n){const key=[a,b-g,b-a].join();out.set(key,(out.get(key)||0)+1);continue}
  const room=B-a-(b-g);
  for(let u=0;u<=room;u++)for(let v=0;v<=room-u;v++){
   if(!u&&!v&&!c)continue;
   const d=c+pow(b)-pow(b+v)-pow(a)+pow(a+u);
   if(d%3n===0n)q.push([a+u,b+v,2n*d/3n]);
  }
 }
 return [...out].sort((a,b)=>a[0].localeCompare(b[0]));
}
const want=[
 [["1,1,0",1],["1,2,1",1],["2,1,-1",1]],
 [["5,2,-2",2],["5,3,-1",2],["6,2,-3",2],["6,3,-2",6]],
 [["6,2,-2",2],["6,3,-1",2],["7,2,-3",2]],
 [["7,2,-2",1]],[],[],[],[]
];
for(let g=0;g<=7;g++){
 const got=seams(g,g===0?3:9);
 if(JSON.stringify(got)!==JSON.stringify(want[g]))throw Error("seam "+g+" "+JSON.stringify(got));
}

function census(K) {
const S=[[0,0,0]], E=[[]], ids=new Map([["0,0,0",0]]), pow=2**K;
const w=(a,u)=>2**(K-a)-2**(K-a-u);
for(let i=0;i<S.length;i++){
 const [a,b,c]=S[i];
 for(let u=0;u<=K-a;u++)for(let v=0;v<=K-b;v++){
 let d=c+w(b,v)-w(a,u);
 if(d%3)continue;
 let q=[a+u,b+v,2*d/3],key=q.join();
 if(!ids.has(key)){ids.set(key,S.length);S.push(q);E.push([])}
 E[i].push(ids.get(key));
 }
}
const accepts=S.map(([a,b,c])=>a===K&&b===K&&c>0);
const memo=new Map;
function go(i) {
 if(memo.has(i))return memo.get(i);
 let best=accepts[i]?{l:0,n:1n,d:0}:null;
 let loop=E[i].includes(i)?1:0;
 for(let j of E[i])if(j!==i){let t=go(j);if(t){if(!best||t.l>best.l)best={l:t.l,n:t.n,d:t.d+1};else if(t.l===best.l){best.n+=t.n;best.d=Math.max(best.d,t.d+1)}}}
 if(best)best.l+=loop;
 memo.set(i,best);return best;
}
let best=null;
for(let j of E[0]) if(S[j][0]!==S[j][1]){let t=go(j);if(t){if(!best||t.l>best.l)best={...t,d:t.d+1};else if(t.l===best.l){best.n+=t.n;best.d=Math.max(best.d,t.d+1)}}}
return {K,states:S.length,productive:memo.size,live:[...memo.values()].filter(Boolean).length,degree:best?.l-1,leadingNumerator:String(best?.n),depth:best?.d};
}

for(let K=0;K<=14;K++){
 const q=census(K);
 if(K<4 ? q.leadingNumerator!=="undefined" : q.degree!==Math.floor((K-2)/4))throw Error("degree "+K);
 if(K>=6&&(K-2)%4===0&&q.leadingNumerator!==String(2n*4n**BigInt((K-6)/4)))throw Error("leading "+K);
 console.log(q);
}