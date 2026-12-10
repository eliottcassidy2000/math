'use strict';
function pop(x){let z=0;while(x){x&=x-1;z++;}return z;}
const local=new Set([0]);for(let a=0;a<8;a++)for(let b=0;b<2;b++){let m=0;for(let x=0;x<8;x++)if((pop(x&a)&1)===b)m|=1<<x;local.add(m);}
function stalled(m){let union=0;for(const c of local)if((c&m)===c)union|=c;return union===m;}
const A=[...Array(256).keys()].filter(x=>x&&stalled(x));
const foundation=[0xf0,0xcc,0xaa,0xff], expr=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>{let v=0;for(let k=0;k<4;k++)for(let l=0;l<4;l++)if((foundation[k]>>i&1)&&(foundation[l]>>j&1))v|=1<<(4*k+l);return v;}));
function rankObserved(rows){const B=[];let rank=0;for(let i=0;i<8;i++)for(let j=0;j<8;j++)if(!((rows[i]??0)>>j&1)){let z=expr[i][j];while(z){let d=31-Math.clz32(z);if(B[d])z^=B[d];else{B[d]=z;rank++;if(rank===16)return rank;break;}}}return rank;}
function run(R,C,W){
 const Rmask=(1<<R)-1,Cmask=(1<<C)-1, opts=A.filter(m=>(m&Cmask)===m), allowed=A.filter(m=>(m&Rmask)===m);
 const poss=Array.from({length:R+1},(_,i)=>{let M=new Map;for(const x of allowed){const k=x&((1<<i)-1);if(!M.has(k)||M.get(k)>pop(x))M.set(k,pop(x));}return M;});
 const col=Array(C).fill(0), rows=[];let seen=0;
 function dfs(i,w){
  if(w+4*(R-i)>W||w+C*(R-i)<W)return;
  if(i===R){if(w!==W)return;seen++;if(rankObserved(rows)===16)throw Error("smaller witness "+JSON.stringify({R,C,W,rows}));return;}
  for(const m of opts){
   const v=pop(m);if(w+v+4*(R-i-1)>W)continue;
   let sum=0,ok=true;
   for(let j=0;j<C;j++){const z=col[j]|((m>>j&1)<<i);if(!poss[i+1].has(z)){ok=false;break;}sum+=poss[i+1].get(z);}
   if(!ok||sum>W)continue;
   for(let j=0;j<C;j++)col[j]|=(m>>j&1)<<i;
   rows.push(m);dfs(i+1,w+v);rows.pop();
   for(let j=0;j<C;j++)col[j]&=(1<<i)-1;
  }
 }
 dfs(0,0);return seen;
}
let cells=0,rejected=0;
for(let w=24;w<35;w++)for(let r=6;r<=8;r++)for(let c=r;c<=8;c++)if(w>=4*c){cells++;rejected+=run(r,c,w);}
const rows=[0x0f,0x33,0x55,0x69,0x99,0xa5,0xc3,0xfe];
const cols=Array.from({length:8},(_,j)=>rows.reduce((a,x,i)=>a|((x>>j&1)<<i),0));
if(rows.reduce((a,x)=>a+pop(x),0)!==35||!rows.every(stalled)||!cols.every(stalled)||rankObserved(rows)!==16)throw Error("witness");
console.log(JSON.stringify({cells,rejected,min:35,rows,cols,observedRank:16}));

