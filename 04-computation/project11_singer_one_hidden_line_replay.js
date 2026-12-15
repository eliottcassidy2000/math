function census(r,e,poly){
const Q=1<<e, mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=poly;}return z;};
const pow=(a,n)=>{let z=1;while(n){if(n&1)z=mul(z,a);a=mul(a,a);n>>=1;}return z;};
for(let i=0;i<Q;i++)if(pow(i,Q)!==i)throw Error("not field");
const span=a=>a.reduce((v,b)=>[...v,...v.map(x=>x^b)],[0]);let B=[];for(let x=1;x<Q;x++)if((pow(x,2**r)^mul(x,x)^x)===0&&!span(B).includes(x))B.push(x);
if(B.length!==r)throw Error("space degree");
function rref(rows,m){let a=rows.map(x=>x.slice()),t=0,p=[];for(let j=0;j<m&&t<a.length;j++){let k=t;while(k<a.length&&!a[k][j])k++;if(k===a.length)continue;[a[k],a[t]]=[a[t],a[k]];let u=pow(a[t][j],Q-2);a[t]=a[t].map(x=>mul(x,u));for(let l=0;l<a.length;l++)if(l!==t&&a[l][j]){let c=a[l][j];a[l]=a[l].map((x,i)=>x^mul(c,a[t][i]));}p.push(j);t++;}return [a.slice(0,t),p];}
function ker(rows,m){let [a,p]=rref(rows,m),out=[];for(let j=0;j<m;j++)if(!p.includes(j)){let v=Array(m).fill(0);v[j]=1;for(let i=0;i<p.length;i++)v[p[i]]=a[i][j];out.push(v);}return out;}
function core(rows,m){let k=ker(rows,m),a=[];for(let j=0;j<e;j++){a.push(...k);k=k.map(x=>x.map(y=>mul(y,y)));}return m-rref(a,m)[0].length;}
const full=[B];for(let j=1;j<e;j++)full.push(full.at(-1).map(x=>mul(x,x)));
const vectors=new Map();for(let mask=1;mask<2**e;mask++){let ids=full.map((_,i)=>i).filter(i=>(mask>>i)&1);if(ids.length>=r)continue;let W=ids.map(i=>full[i]),[A]=rref(W,r);vectors.set(JSON.stringify(A),{A,ids});}
const hist={},examples={};for(let {A,ids} of vectors.values()){let d=A.length,n=null;for(let a=1;a<2**r;a++){let j=31-Math.clz32(a & -a);let y=core(A.map(v=>v.map((x,i)=>x^(((a>>i)&1)?v[j]:0)).filter((_,i)=>i!==j)),r-1);if(n!==null&&y!==n)throw Error("kernel invariance");n=y;}if(n!==(d===r-1?r-1:0))throw Error("dichotomy");let key=[d,n].join(",");hist[key]=(hist[key]??0)+1;examples[key]=ids;}
return {r,e,hist,examples};}
console.log(census(3,7,131)); console.log(census(4,15,32771));
