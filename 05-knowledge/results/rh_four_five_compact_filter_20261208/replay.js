const ok=(x,s)=>{if(!x)throw Error(s);};
for(let N=1;N<=15;N++){
const g=new Map();const add=(i,j,d)=>{let k=i+':'+j;g.set(k,(g.get(k)??0)+d);};
// Each coefficient has a common positive scale r^(3/2)*c^(-3/2).
// Scale contributions at a given grid address by that factor.
for(let i=0;i<N;i++)for(let j=0;j<N;j++){add(i-1,j+1,1);add(i,j,-Math.sqrt(1.25));}
const outgoing=[...g].filter(([_,x])=>x>0);
ok(outgoing.length===2*N-1,'wrong number of positive corners');
for(const [k] of outgoing){const [i,j]=k.split(':').map(Number);ok(i===-1||j===N,'interior upward knot');}
if(N<5) console.log({N,rawReads:N*N,upwardFamilies:outgoing.length});
}
const D=(N,s)=>{let a=0,b=0;for(let j=0;j<N;j++){a+=Math.cos(j*s);b+=Math.sin(j*s);}return Math.hypot(a,b)/N;};
for(const b of [4,5]){
const other=9-b,g=2*Math.PI/Math.log(b);
for(const N of [10,100,1000]){
 ok(Math.abs(D(N,g*Math.log(b))-1)<1e-9,'resonance');
 ok(D(N,g*Math.log(other))<=1/(N*Math.abs(Math.sin(g*Math.log(other)/2)))+1e-10,'other clock bound');
 console.log({b,N,otherClock:D(N,g*Math.log(other))});
}}
