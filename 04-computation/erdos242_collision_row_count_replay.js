
function count(P,r,X){
 let F=X,pow=[];for(let q=2;q*q<=F;q++)if(F%q===0){let a=0;while(F%q===0){F/=q;a++}pow.push([q,a]);}if(F>1)pow.push([F,1]);
 const inv=q=>{for(let i=1;i<r;i++)if(i*q%r===1)return i;throw Error('nonunit');};
 let n=0;
 function dfs(F,x){if(F===pow.length){n+=+(x===r-1);return;}
  const [q,z]=pow[F],i=inv(q%r);let u=x;
  for(let k=0;k<z;k++)u=u*i%r;
  for(let k=-z;k<=z;k++){dfs(F+1,u);u=u*q%r;}
 }
 for(const u of [inv(P%r),1,P%r])dfs(0,u);
 return {P,r,X,pow,k:n/2};
}

function prime(x){if(x<2)return false;for(let i=2;i*i<=x;i++)if(x%i===0)return false;return true;}
const tbl=[[383041,23,6],[12844441,47,4],[498672721,263,3],[109214873,479,2]];
for(const [P,r,k] of tbl){
 const d=(r-1)/2,X=(P+r)/4,t=count(P,r,X);
 if(P%r!==r-1||P%d!==d-1||!prime(P)||!prime(d)||!prime(r)||t.k!==k)throw Error(JSON.stringify(t));
 console.log(JSON.stringify(t));
}
for(const P of [1579,1051,158611])if(!prime(P))throw Error('private factor');
for(let e=0;e<=20;e++){
 let k=0;const r=263,d=131,T=(e%2?r-1:1)*((r+1)/4)%r;
 function rat(a,j){let v=1;for(let i=0;i<Math.abs(j);i++)v=v*a%r;if(j>=0)return v;for(let i=1;i<r;i++)if(i*v%r===1)return i;throw Error('unit');}
 for(let x=-1;x<=1;x++)for(let y=-e;y<=e;y++)for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let w=-1;w<=1;w++)for(let z=-1;z<=1;z++){
  let n=rat(r-1,x+y)*rat(2,i)*rat(d,j)%r*rat(3,w)%r*rat(T,z)%r;if(n===r-1)k++;
 }
 if(k!==(e%2?15*e+7:15*e+6))throw Error('formula '+e+' '+k);
}
