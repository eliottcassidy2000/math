const N=191913031,Lo=N-20000;
const b=new Uint8Array(N-Lo+1);
for(let q=2;q*q<=N;q++){let prime=true;for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break;}if(!prime)continue;
for(let j=Math.ceil(Lo/q)*q;j<=N;j+=q)b[j-Lo]=1;}
const p=[];for(let j=Lo;j<=N;j++)if(!b[j-Lo])p.push(j);
const D=250,last=p.slice(-(D+2)),g=last.slice(1).map((x,i)=>(x-last[i])/2);const X=g.pop();let a=g,t=[];
for(let d=0;d<D;d++){t.push(a.at(-1));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
const expected=[8,1,0,4,1,0,2];
if(JSON.stringify(t.slice(0,7))!==JSON.stringify(expected))throw Error('marked prefix');
if(t.slice(7).some(v=>v>1)||X!==124||last.at(-2)!==191912783)throw Error("bad inputs");
let S=0,hit={},F=[];
for(let i=0;i<t.length;i++){
 S+=t[i];
 let q=i+1;
 const out=t.slice(0,q).reduce((x,c)=>Math.abs(x-c),X);
 if(q>=30){for(let x=0;x<=S+20;x++){
  const v=t.slice(0,q).reduce((v,c)=>Math.abs(v-c),x), pred=x>=S?x-S:(S-x)%2;
  if(pred!==v)throw Error("profile");
 }}
 for(const h of [8,6,4,2])if(2*out<=h&&hit[h]===undefined)hit[h]=q+1;
 if([172,229,230,235].includes(q+1))F.push({d:q+1,S,raw:2*out});
}
if(F[0].raw!==58)throw Error("missed anchor");
console.log({X,F,hit});
if(JSON.stringify(hit)!==JSON.stringify({'2':224,'4':223,'6':221,'8':216}))throw Error('wrong local caps');
