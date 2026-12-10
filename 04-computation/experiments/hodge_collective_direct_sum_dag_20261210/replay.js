function ok(b,m){if(!b)throw Error(m);}
const index=[[0,1],[0,2],[0,3],[1,2]];
function read(v,w){let x=0;for(let i=0;i<4;i++){const [a,b]=index[i];x|=(((v>>a&1)&(w>>b&1))^((v>>b&1)&(w>>a&1)))<<i;}return x;}
const local=Array(16).fill(0);
for(let v=0;v<16;v++)for(let w=0;w<16;w++)local[read(v,w)]++;
ok(local[0]===64&&local[12]===0&&local.every((t,i)=>i===12||t>0),"local image");
for(let k=1;k<=2;k++){
 const n=16**k;let zero=0;
 for(let x=0;x<n;x++)for(let y=0;y<n;y++){
  let active=false;for(let i=0;i<k;i++)active||=read(x>>(4*i)&15,y>>(4*i)&15)!==0;
  if(!active)zero++;
 }
 ok(zero===64**k,"product zero count");
}
const bin=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;};
let seq=[1];
for(let k=1;k<=3;k++){
 const E=[];for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(i!==j)E.push([i,j]);
 let cnt=0,min=Infinity,max=0,boards=0;
 for(let z=0;z<8**E.length;z++){
  boards++;const M=Array.from({length:k},()=>Array(k).fill(0));
  for(let t=0;t<E.length;t++){const [i,j]=E[t];M[i][j]=z>>(3*t)&7;}
  let acyclic=true,S=(1<<k)-1;
  while(S){
   let src=-1;
   for(let i=0;i<k;i++)if((S>>i&1)&&M[i].every((v,j)=>!v||!(S>>j&1))){src=i;break;}
   if(src<0){acyclic=false;break;}S^=1<<src;
  }
  let cover=true;
  for(let S=1;S<1<<k;S++){
   let hit=false;
   for(let i=0;i<k;i++)if(S>>i&1){
    let v=0;for(let j=0;j<k;j++)if(S>>j&1)v^=M[i][j];
    if(v===0)hit=true;
   }
   if(!hit){cover=false;break;}
  }
  ok(acyclic===cover,"DAG equivalence");
  if(!cover)continue;cnt++;
  let simples=0;
  for(let i=0;i<k;i++)for(let y=1;y<4;y++){
   if(M[i].every(v=>{const t=v&y;return ((t&1)^((t>>1)&1))===0;}))simples++;
  }
  min=Math.min(min,simples);max=Math.max(max,simples);
 }
 let pred=0;for(let j=1;j<=k;j++)pred+=(-1)**(j+1)*bin(k,j)*8**(j*(k-j))*seq[k-j];
 seq.push(pred);ok(pred===cnt&&min===(k===1?3:4)&&max===3*k,"count and simple extrema");
 console.log({k,labeledMatrices:boards,optimalCodes:cnt,simpleMinimum:min,simpleMaximum:max});
}