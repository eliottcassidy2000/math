const lim=2000000,S=new Uint8Array(lim+1),p=[];
for(let x=2;x<=lim;x++)if(!S[x]){if(x>=5)p.push(x);for(let y=x*x;y<=lim;y+=x)S[y]=1;}
const pc=x=>x.toString(2).replace(/0/g,"").length;
let hist={},c=0, examples=[];
for(let i=0;i<p.length;){let j=i+1;while(j<p.length&&p[j]%6===p[i]%6)j++;let N=j-i+1;
if(i>0&&j<p.length&&N>=4&&(N&(N-1))===0){const pp=p.slice(i-1,j+1),q=pp.map(x=>(x-1)/2);
let v=q.slice(1).map((x,k)=>x-q[k]), C=0,count=0;
for(let k=1;k<N;k++){let R=N-1-k;v=v.slice(1).map((x,a)=>{let d=x-v[a];if((a&R)===a){count++;if(d<0)C^=(-d)%2;}return Math.abs(d);});}
const s=pc(N-1); if(count!==3**s-N||v[0]%4!==(q[0]+q[N]+2*q[N/2]+2*C)%4)throw Error("signed Pascal failure");
let left=q[1]-q[0],right=q[N]-q[N-1],loss=0, rows=q.slice(2,N).map((x,k)=>x-q[k+1]);while(rows.length){const a=rows[0],b=rows.at(-1);loss^=(a>left)^(b>right);left=Math.abs(left-a);right=Math.abs(right-b);rows=rows.slice(1).map((x,k)=>Math.abs(x-rows[k]));}if(Math.abs(left-right)!==v[0]||((v[0]%3===0)!==Boolean(loss)))throw Error("loss parity");
if([2273,10889].includes(pp[0]))examples.push([pp,C,v[0],loss]);
hist[N]=(hist[N]??0)+1;c++;}i=j;}
if(c!==9714||JSON.stringify(examples)!==JSON.stringify([[[2273,2281,2287,2293,2297],1,0,1],[[10889,10891,10903,10909,10937],0,6,1]]))throw Error("census");
console.log({c,hist,examples});