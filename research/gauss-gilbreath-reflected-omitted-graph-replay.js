// node research/gauss-gilbreath-reflected-omitted-graph-replay.js
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const C2=n=>n*(n-1)/2, data=[];
for(let n=3;n<=9;n++)for(let a=0;a<=Math.floor(n/2);a++){
 const N=1<<n,A=(1<<a)-1, odd=[];
 for(let u=0;u<N;u++)if(pop(u)===4&&pop(u&A)%2===1)odd.push(u);
 const ext=[];
 for(let u=0;u<N;u++)if(pop(u)===3)ext.push(odd.filter(v=>(v&u)===u).length);
 data.push([n,a,n+C2(a)+C2(n-a),odd.length,ext.filter(x=>x===n-3).length]);
}
const row=(n,a)=>data.find(x=>x[0]===n&&x[1]===a);
if(JSON.stringify(row(7,3))!=='[7,3,16,16,1]'||row(7,2)[3]!==20||row(8,4)[3]!==32||row(8,3)[3]!==35||row(9,4)[2]!==25)throw Error('certificate');
for(let n=2;n<=7;n++){
 const k=1<<n,A=(1<<Math.floor(n/2))-1,B=k-1-A,f=Array(k).fill(0);f[A]=1;f[B]=1;
 for(let b=1;b<k;b*=2)for(let j=0;j<k;j++)if(j&b)f[j]^=f[j^b];
 const jmax=Math.max(...f.map((x,i)=>x?pop(i):-1));
 if(jmax!==n-1||f.reduce((s,x)=>s+x,0)!==[2,4,6,10,14,22][n-2])throw Error('witness');
}
console.log(data);
