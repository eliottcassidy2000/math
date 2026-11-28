
const ok=(a,m)=>{if(!a)throw Error(m)};
const F=x=>(x*x*x-x)/6n;
const S=(x,k)=>x.reduce((s,y)=>s+y**BigInt(k),0n);
const H=x=>x.reduce((s,y)=>s+F(y),0n);
const shapes=[[-2n,-1n,1n,1n,1n],[-2n,0n,0n,0n,2n],[-1n,-1n,-1n,1n,2n]];
for(let m=3n;m<101n;m++)for(let j=0;j<3;j++){
 let x=shapes[j].map(v=>v+m);
 ok(S(x,1)===5n*m&&S(x,2)===5n*m*m+8n&&H(x)===5n*F(m)+4n*m+BigInt(j-1),'triple');
}
const phase=new Map();
for(let a=0;a<8;a++)for(let b=a;b<8;b++)for(let c=b;c<8;c++)for(let d=c;d<8;d++)for(let e=d;e<8;e++){
 const x=[a,b,c,d,e].map(BigInt),key=[S(x,1)%8n,S(x,2)%8n].join(',');
 phase.set(key,(phase.get(key)??0)|(1<<Number(H(x)&3n)));
}
ok([...phase.values()].every(mask=>mask!==15)&&[...phase.values()].some(mask=>mask.toString(2).replaceAll('0','').length===3),'carry bound');
for(let g=1n;g<=1000n;g++){
 // Twice the centers and spreads, to avoid half-integral arithmetic.
 const A=2n*g+8n+(g&1n?0n:1n),B=A+2n,u=g+1n,v=g-1n,z=20n;
 const a=[(A+u)/2n,(A-u)/2n,(B+v)/2n,(B-v)/2n,z];
 const b=[(A+v)/2n,(A-v)/2n,(B+u)/2n,(B-u)/2n,z];
 ok(a.every(x=>x>=1n)&&b.every(x=>x>=1n)&&S(a,1)===S(b,1)&&S(a,2)===S(b,2)&&H(b)-H(a)===g,'fixed moment gap');
}
const edges=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)edges.push([i,j]);
const cols=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 const [a,b]=edges[i],[c,d]=edges[j];if(new Set([a,b,c,d]).size<4)continue;
 const circ=[a,c,b,d,a],v=Array(6).fill(0);
 for(let k=0;k<4;k++){
  let x=circ[k],y=circ[k+1];if(Math.min(x,y)===0)continue;
  v[edges.findIndex(([u,w])=>u===Math.min(x,y)&&w===Math.max(x,y))-4]+=x<y?1:-1;
 }
 cols.push(v);
}
function det(rows) {
 if(rows.length===0)return 1;
 return rows[0].reduce((z,x,i)=>!x?z:z+((-1)**i)*x*det(rows.slice(1).map(a=>a.filter((v,j)=>j!==i))),0);
}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
let index=0;function minors(lo,P){if(P.length===6){index=gcd(index,det(P));return;}
for(let j=lo;j<=cols.length-(6-P.length);j++)minors(j+1,[...P,cols[j]]);}
minors(0,[]);
ok(cols.length===15&&index===2,'Petersen line cycles index');
console.log('Fixed-shell triples, 2-adic optimality, 1000 prescribed gaps, and integral homology index passed.');
