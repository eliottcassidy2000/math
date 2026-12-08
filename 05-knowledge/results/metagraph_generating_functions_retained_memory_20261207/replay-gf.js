/* node replay-gf.js */
const ok=(x,m)=>{if(!x)throw Error(m||"failure");};
const es=n=>{let a=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)a.push([i,j]);return a;};
function matrixCounts(w,r){
 const lens=Array.from({length:w-3},(_,i)=>w-i-2);
 let K=lens.reduce((s,L)=>s+L-2,0),states=1<<K, inputs=1<<lens.length;
 let a=Array.from({length:states},()=>[1,...Array(r).fill(0)]);
 for(let t=0;t<r;t++){
  let b=Array.from({length:states},()=>Array(r+1).fill(0));
  for(let s=0;s<states;s++)for(let x=0;x<inputs;x++){
   let off=0,dest=0,g=true;
   for(let i=0;i<lens.length;i++){let j=lens[i]-2;
    let bits=((s>>off&((1<<j)-1))<<1)|(x>>i&1);
    let last=0,p=[0];for(let a=j;a>=0;a--){last^=bits>>a&1;p.push(last);}
    for(let k=0;k<p.length;k++)if(p[k]!==p[p.length-1-k])g=false;
    dest|=(bits&((1<<j)-1))<<off;off+=j;
   }
   for(let j=0;j<=t;j++)b[dest][j+Number(g)]+=a[s][j];
  } a=b;
 }
 const f=2**((r+1)*r/2+w-3);
 return Array.from({length:r+1},(_,j)=>a.reduce((s,row)=>s+row[j],0)*f);
}
function brute(n,w){const e=es(n),idx=Object.fromEntries(e.map(([i,j],k)=>[i+","+j,k])),L=[];
 for(let a=0;a+w<=n;a++){let t=[];for(let [i,j] of es(w))t.push([idx[[a+i,a+j]],idx[[a+w-1-j,a+w-1-i]]]);L.push(t);}
 const hist=Array(n-w+2).fill(0);
 for(let b=0;b<1<<e.length;b++){let k=0;for(let t of L)if(t.every(([i,j])=>(b>>i&1)===(b>>j&1)))k++;hist[k]++;}
 return hist;
}
let count=0;
for(let n=4;n<=7;n++)for(let w=4;w<=n;w++){
 ok(JSON.stringify(brute(n,w))===JSON.stringify(matrixCounts(w,n-w+1)),"matrix vs frames");count++;
}
for(let y of [0,1,2,5]){
 const a=(3+y)/4, f1=(a+3)/4, p=1/16,q=1/8;
 const u=[1,f1,f1*f1];
 for(let j=3;j<=8;j++)u.push((1+a)*u[j-1]/2-(a*a-1)*u[j-3]/8);
 for(let r=1;r<=8;r++){const b=matrixCounts(6,r),sum=b.reduce((s,v)=>s+v,0);
 // counts are large powers of 2; normalization uses exact binary arithmetic here.
 const f=b.reduce((s,v,i)=>s+v*y**i,0)/sum;
 ok(Math.abs(f-u[r])<1e-10*Math.max(1,Math.abs(f)),"cubic denominator");
 ok(b[r]/sum===(r===1?p:p*p*q**(r-2)),"all blue run");
 }
}
console.log(count+" exhaustive frame comparisons; width-six rational/run tests passed");

function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
function fact(n){let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a;}
function inventory(n,anti){let num=0n;const F=fact(n);
 function part(left,a,start,den,score){
   if(!left){num+=(F/den)*(1n<<BigInt(score));return;}
   for(let l=start;l<=left;l++){
    if(anti?!(l===1&&a.length===0||l%4===2):l%2===0)continue;
    let c=1, gain=Math.floor(l/2);
    for(const j of a){c+=Number(j===l);gain+=gcd(j,l);}
    part(left-l,[...a,l],l,den*BigInt(l*c),score+gain);
   }
 }part(n,[],1,1n,0);
 ok(num%F===0n,"integer inventory");return Number(num/F);
}
const rows=Array.from({length:10},(_,n)=>[inventory(n,false),inventory(n,true)]);
ok(JSON.stringify(rows)===JSON.stringify([[1,1],[1,1],[1,1],[2,2],[4,2],[12,8],[56,12],[456,88],[6880,176],[191536,2752]]),"Burnside");
console.log("ordinary and self-converse inventories checked through nine");
