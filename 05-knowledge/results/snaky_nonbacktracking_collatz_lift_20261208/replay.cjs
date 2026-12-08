const S=[[0,0],[1,0],[2,0],[3,0],[3,1],[4,1]];
const trans=(g,[x,y],hex)=>{let s=g&1?-1:1,t=g&2?-1:1;return [s*x+(hex&&s!==t?s*y:0),t*y];};
const key=p=>p.join(",");
function lifts(hex){
let s=new Set(S.map(key)),gen=[];
for(let g=0;g<4;g++){let B=S.map(p=>trans(g,p,hex)),u=new Map();
for(let [x,y] of S)for(let [a,b] of B){let i=x-a,j=y-b,v=B.map(([a,b])=>[a+i,b+j]);if(v.filter(p=>s.has(key(p))).length===4)u.set(key([i,j]),[i,j,g]);}
gen.push(...u.values());}
let idx=new Map(gen.map((x,i)=>[key(x),i])), inv=gen.map(([x,y,g])=>idx.get(key([...trans(g,[-x,-y],hex),g])));
if(gen.length!==8||inv.some(x=>x===undefined))throw Error("gen");
let H=[1n],V=[1],d=new Map([[key([0,0,0,-1]),1n]]);
for(let i=1;i<=12;i++){let q=new Map();
 for(let [u,v] of d){let [x,y,g,l]=u.split(",").map(Number);for(let j=0;j<gen.length;j++){if(l>=0&&j===inv[l])continue;let [a,b,h]=gen[j],[c,e]=trans(g,[a,b],hex),w=key([x+c,y+e,g^h,j]);q.set(w,(q.get(w)??0n)+v);}}
 d=q;let z=0n;for(let j=0;j<gen.length;j++)z+=d.get(key([0,0,0,j]))??0n;H.push(z);V.push(d.size);
}
return {gen,inv,H:H.map(String),V};
}
function word(w){let c=0,even=1,x=0,y=0,A=1,B=0,H=1;
 for(let b of w){c=(c+(b==="1"?1:2))%3;let [u,v]=[[0,0],[1,0],[0,1]][c];x+=even*u;y+=even*v;even=-even;if(b==="1"){A*=3;B=3*B+H;}H*=2;}
 return {w,c,shore:even,x,y,A,B,H};}
function counts(k,m){let d=0,h=0,b=0;for(let i=0;i<1<<k;i++){let a=word(i.toString(2).padStart(k,"0"));let c=a.c===0&&a.shore===1&&a.x===0&&a.y===0,n=0;for(let x=0;x<m;x++)if(((a.H-a.A)*x-a.B)%m===0)n++;if(c){d++;h+=n;}b+=n;}
return {k,m,geometricWords:d,arithmeticAddresses:b,both:h};}
const a=lifts(false),b=lifts(true),gen=a.gen,inv=a.inv;
function verifyEndpoints(n){let only=[0,0],hist={};function rec(i,last,x,y,u,v,g){if(i===n){let a=x===0&&y===0&&g===0,b=u===0&&v===0&&g===0;if(a!==b){let z=a?0:1;only[z]++;let f=z+":"+key(a?[u,v]:[x,y]);hist[f]=(hist[f]||0)+1;}return;}
 for(let j=0;j<8;j++)if(last<0||j!==inv[last]){let [h,t,q]=gen[j],[d,e]=trans(g,[h,t],false),[f,k]=trans(g,[h,t],true);rec(i+1,j,x+d,y+e,u+f,v+k,g^q);}}rec(0,-1,0,0,0,0,0);return {n,only,hist};}
console.log({square:a,hex:b,endpoint:[1,2,3,4,5,6].map(verifyEndpoints),words:["000000","111111","10","01"].map(word),joint:[2,4,6,8,10,12].map(k=>counts(k,19))});