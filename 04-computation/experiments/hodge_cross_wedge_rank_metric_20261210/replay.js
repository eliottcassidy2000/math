const ok=(a,m)=>{if(!a)throw Error(m);};
function par(x){x^=x>>2;x^=x>>1;return x&1;}
function rank(rows){
 const p=[];let r=0;
 for(let x of rows){while(x){const i=31-Math.clz32(x);if(p[i])x^=p[i];else{p[i]=x;r++;break;}}}
 return r;
}
const p5=[[1,9],[2,19],[3,27],[3,22],[4,8],[4,24],[5,15],[5,29],[6,4],[6,28],[7,1],[7,6]];
function mul(x,y){let a=0;for(;y;y>>=1){if(y&1)a^=x;x<<=1;if(x&8)x^=11;}return a;}
function tr(x){return x^mul(x,x)^mul(mul(x,x),mul(x,x));}
const p3=[];
for(let x=1;x<8;x++){
 const y=Array.from({length:7},(_,j)=>j+1).find(j=>mul(j,x)===1);
 const second=[1,2,4].reduce((r,j,l)=>r|(tr(mul(j,y))<<l),0);
 p3.push([x,second]);
}
const p4=[...p3,[1,8],[2,8],[4,8]];
function test(b,S){
 const out=[];
 for(let k=1;k<8;k++){
  const [x,y]=Array.from({length:7},(_,i)=>i+1).filter(t=>!par(t&k));
  const v=rank(S.map(([u,w])=>(par(x&u)?w:0)|(par(y&u)?w<<b:0)));
  ok(v===2*b,"bad two-plane restriction");
  out.push(v);
 }
 ok(S.length===Math.ceil(7*b/3),"length");
 console.log({b,measurements:S.length,twoPlaneRanks:out});
}
test(3,p3);test(4,p4);test(5,p5);
let bad=0,good=0;
for(let x=0;x<1<<15;x++){
 const rows=[x&31,(x>>5)&31,(x>>10)&31];
 const kills=p5.every(([u,v])=>{
  let a=0;for(let i=0;i<3;i++)if(u>>i&1)a^=rows[i];
  return ![0,1,2,3,4].reduce((r,j)=>r^((a&v)>>j&1),0);
 });
 if(kills&&x){ok(rank(rows)===3,"kernel rank");good++;}
 else bad++;
}
ok(good===7,"unexpected kernel dimension");
console.log({fiveBlockMatrices:bad+good,nonzeroKernel:good});