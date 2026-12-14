const result=(()=>{
const f=[0,0,-7560,10080,-4725,756], g=[0,0,-6210,6900,-2415,276], L=1449;
const mod=(a,p)=>(a%p+p)%p, evalp=(a,x,p)=>a.reduceRight((r,b)=>mod(r*x+b,p),0);
const is=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
if(evalp(f,1,1000003)!==1000003-L||evalp(g,1,1000003)!==1000003-L)throw Error("normalizations");
let dplus=0,dminus=0;
function perm(a){if(a.length===5){if(a.some((v,i)=>v===i))return;let k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(a[i]>a[j])k++;if(k&1)dminus++;else dplus++;return;}
for(let j=0;j<5;j++)if(!a.includes(j))perm([...a,j]);}
perm([]);
if(dplus!==24||dminus!==20)throw Error("derangements");
const rows=[];
for(const p of [101,239,503,1009,2003,4001,8009,16001,32003,64007,128021,256019].filter(is)){
  const A=new Uint8Array(p),B=new Uint8Array(p),C=new Uint8Array(p),D=new Uint8Array(p);
  for(let x=0;x<p;x++){const u=evalp(f,x,p),v=evalp(g,x,p);A[mod(-u,p)]=1;B[mod(-v,p)]=1;C[mod(L-u,p)]=1;D[mod(-2*v,p)]=1;}
  let same=0,tri=0,pa=0,pb=0,pc=0;
  for(let x=0;x<p;x++){if(!A[x]&&!B[x])same++;if(!A[x]&&!C[x])pa++;if(!A[x]&&!D[x])pb++;if(!C[x]&&!D[x])pc++;if(!A[x]&&!C[x]&&!D[x])tri++;}
  rows.push({p,sign:(p%5===1||p%5===4)?1:-1,same,tri,pairs:[pa,pb,pc]});
}
return {dplus,dminus,rows};
})();
console.log(JSON.stringify(result,null,2));
