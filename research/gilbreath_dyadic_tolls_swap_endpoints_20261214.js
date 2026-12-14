const N=3000000,s=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!s[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)s[j]=1;}
function W(r){let z=0;while(r.length){z+=r[0];r=r.slice(1).map((v,j)=>Math.abs(v-r[j]));}return z;}
let count=0,found={},seed=101;
const rnd=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%m;};
for(let k=0;k<4000;k++){
 const n=1+rnd(43), Q=1+rnd(40), c=rnd(Q), x=Array.from({length:n},()=>rnd(30)), a=x.map(z=>c+Q*z);
 let bit=0;for(let u=1;u<=n;u++)if((u&n)===u)bit^=x[u-1]&1;
 if(W(a)%(2*Q)!==(c+Q*bit))throw Error("submask");
 if((n&(n-1))===0&&W(a.slice().reverse())%(2*Q)!==a[0]%(2*Q))throw Error("right");
}
for(let i=3;i+4<p.length;i++){
 const g=p.slice(i+1,i+5).map((x,j)=>(x-p[i+j])/6);
 if(g.some(x=>!Number.isInteger(x)||x%2!==g[0]%2)||g[0]%4!==g[3]%4||g.every(x=>x===g[0]))continue;
 count++;const w=[W(g),W(g.slice().reverse())],k=g[0]%2;
 if(w[0]<g[0]+4||w[1]<g[3]+4)throw Error(i);
 if(w[0]===g[0]+4&&w[1]===g[3]+4&&!found[k])found[k]=[p.slice(i,i+5),g,w];
}
console.log({count,found});
