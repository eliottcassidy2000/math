function support(t){const s=new Set();for(let j=t;;j=(j-1)&t){s.add(j);if(!j)return s;}}
function overlap(t,s){let a=1,b=0;while(t||s){[a,b]=(t&1)?((s&1)?[a,a+2*b]:[2*a+b,b]):((s&1)?[0,b]:[a,0]);t>>=1;s>>=1;}return a;}
for(let t=0;t<512;t++){let p=support(t);for(let s=0;s<512;s++)if(overlap(t,s)!==[...p].filter(x=>p.has(x+s)).length)throw Error([t,s]);for(let j=0;j<10;j++){let r=0;while(t&(1<<(j+r)))r++;if(overlap(t,2**j)!==(2**r-1)*p.size/2**r)throw Error([t,j,r]);}}
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){const arcs=[[0,1],[3,1],[1,2],a?[2,0]:[0,2],b?[2,3]:[3,2],c?[0,3]:[3,0]];const p=(v=[])=>v.length===4?+[0,1,2].every(i=>arcs.some(([x,y])=>x===v[i]&&y===v[i+1])):[0,1,2,3].filter(x=>!v.includes(x)).reduce((s,x)=>s+p([...v,x]),0);if(p()!==1+2*((a|b)+(1-c)*b+c*a))throw Error([a,b,c,p()]);}
console.log("262144 overlaps, 5120 dyadic cases, 8 tournament cases");
