// Exact arithmetic controls for marked tournament gaps and Berggren digits.
const a=(x,m="assertion")=>{if(!x)throw Error(m)};
const mod=(x,p)=>(x%p+p)%p;
const mats=[[0,1,-1,2],[0,1,1,2],[1,0,2,1]];
const labels="LMR";
const mul=([x,y,z,w],[A,B,C,D],p)=>[x*A+y*C,x*B+y*D,z*A+w*C,z*B+w*D].map(t=>mod(t,p));
const fix=([x,y,z,w],p)=>{const h=[x,y,z,w].find(i=>i%p);let k=1;while(h*k%p!==1)k++;return [x,y,z,w].map(t=>t*k%p);};
const key=M=>[3,5].flatMap(p=>fix(M.map(x=>x%p),p)).join("");
function matrix(w){let M=[1,0,0,1];for(const b of w)M=mul(mats[labels.indexOf(b)],M,15);return M;}
const target=[[4,0,0,1],[1,3,0,1],[1,5,0,1],[0,14,1,0]];
const state=[{M:[1,0,0,1],w:""}], seen=new Map([[key(state[0].M),""]]);
for(let i=0;i<state.length;i++)for(let j=0;j<3;j++){
 const M=mul(mats[j],state[i].M,15),k=key(M);
 if(!seen.has(k)){const w=state[i].w+labels[j];seen.set(k,w);state.push({M,w});}
}
const answer=target.map(M=>seen.get(key(M)));
console.log("group and short ordered branch words",state.length,answer,answer.map(matrix).map(x=>x.join(",")));
function act(M,x,p){
 const m=x===p?1:x,n=x===p?0:1;
 const u=mod(M[0]*m+M[1]*n,p),v=mod(M[2]*m+M[3]*n,p);
 if(!v){a(u!==0);return p;}
 let d=0;while(mod(v*d,p)!==u)d++;return d;
}
const states=Array.from({length:24},(_,i)=>[Math.floor(i/6),i%6]);
const inv=(x,p)=>{if(x===p)return 0;if(x===0)return p;let k=1;while(k*x%p!==1)k++;return k;};
const actInverse=(M,x,p)=>inv(act(M,inv(x,p),p),p);
const g=(x,M)=>6*actInverse(M,states[x][0],3)+actInverse(M,states[x][1],5);
let diam=0,aff=0,layers=[];
for(let s=0;s<24;s++){
 const seen=Array(24).fill(-1),q=[s];seen[s]=0;
 for(let i=0;i<q.length;i++)for(const M of mats){let t=g(q[i],M);if(seen[t]<0){seen[t]=seen[q[i]]+1;q.push(t);}}
 a(q.length===24);
 diam=Math.max(diam,...seen);aff=Math.max(aff,...seen.filter((_,i)=>states[i][0]<3&&states[i][1]<5));
 let L=new Set([s]),h=0;while(L.size<24){a(h<20);L=new Set([...L].flatMap(i=>mats.map(M=>g(i,M))));h++}layers.push(h);
}
a(state.length===1440&&answer[0]==="LLRRRL"&&diam===5&&aff===5&&Math.max(...layers)===5);
console.log("diameter, affine target max, exact-length saturation range",diam,aff,Math.min(...layers),Math.max(...layers));
let W=new Map([[14,""]]); // x=n/m=2 in both fields at (3,4,5)
for(let k=0;k<5;k++){const Next=new Map();for(const [v,w] of W)for(let j=0;j<3;j++){const d=g(v,mats[j]);if(!Next.has(d))Next.set(d,w+labels[j]);}W=Next;}
const grid=Array.from({length:3},(_,r)=>Array.from({length:5},(_,i)=>W.get(6*r+i)));
console.log("root depth-five affine grid",grid);

function gaps(b){
 const v=[1,...b,0];return v.flatMap((x,i)=>x&&!v[i+1]?[i]:[]);
}
let last;
for(let n=0;n<=12;n++){
 const tally=new Map();
 for(let m=0;m<(1<<n);m++){const b=Array.from({length:n},(_,i)=>m>>i&1),v=gaps(b); const asc=[1,...b,0].slice(1).reduce((s,x,i)=>s+(x&&![1,...b,0][i]),0);a(v.length-asc===1);
  tally.set(v.join(),1+(tally.get(v.join())??0));}
 for(let s=1;s<(1<<(n+1));s++){
  const v=Array.from({length:n+1},(_,i)=>i).filter(i=>s>>i&1);
  const mult=v.slice(1).reduce((p,x,i)=>p*(x-v[i]-1),1);
  a((tally.get(v.join())??0)===mult);
 }
 if(n===4)last=[...tally];
}
const anti=[[0,0],[0,1],[1,0],[1,1]].map(([x,y])=>gaps([x,y,1-y,1-x]).join(""));
a(anti.join()==="04,024,13,2");
console.log("four symmetric words on five gaps",anti);

function mpow(A,e,M){let Z=[1,0,0,1];while(e){if(e%2)Z=mul(A,Z,M);A=mul(A,A,M);e=Math.floor(e/2);}return Z;}
for(let e=1;e<=7;e++){
 const h=5**e,N=3*h;
 let u=2, q=5;
 for(let i=1;i<e;i++){const old=u;for(let t=0;t<5;t++){u=old+t*q;if((u*u+1)%(5*q)===0)break;}q*=5;a((u*u+1)%q===0);}
 const t=[u,u+h,u+2*h].find(x=>x%3===1);
 let ti=mod(t%3===1?t:0,N);
 // For the chosen t, t^2 equals 1 modulo 3 and -1 modulo 5^e, so t^4=1.
 ti=mod(ti*mod(ti*ti,N),N);
 a(t*ti%N===1);
 const b=(N-1)/2;
 const U=e=>mul(mpow(mats[2],b,N),mul(mpow(mats[0],mod(e,N),N),mpow(mats[2],N-b,N),N),N);
 const V=e=>mpow(mats[2],mod(e*((N+1)/2),N),N);
 const w=(x,xi)=>mul(U(x),mul(V(-xi),U(x),N),N);
 const output=mul(w(t,ti),w(-1,-1),N);
 a(output.join()=== [t,0,0,ti].join());
 a(mod(ti*ti,3)===1&&mod(ti*ti,h)===h-1);
}
console.log("compiled positive-word reflection at precisions 3*5^1 through 3*5^7");
