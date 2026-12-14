const N=2e6, B=new Uint8Array(N+1), p=[];
for(let i=2;i<=N;i++)if(!B[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)B[j]=1;}
const g=p.slice(2).map((q,i)=>(q-p[i+1])/2);
function data(a){let l=[],r=[];while(a.length){l.push(a[0]);r.push(a.at(-1));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return [l,r];}
const f=(x,a)=>a.reduce((t,b)=>Math.abs(t-b),x), sum=a=>a.reduce((x,y)=>x+y,0);
function check(sides){
 let [l,r]=sides;if(l.at(-2)>r.at(-2))[l,r]=[r,l];
 const a=l.at(-2),b=r.at(-2),c=l.at(-1),L=sum(l),R=sum(r);
 const h=l.slice(0,-2).filter(Boolean).at(-1)||0;
 if(a===0||a===b||h===0)return;
 const m=Math.min(a,b-a,h), t0=-(c+a);
 for(let d=0;d<=m;d++)if(Math.abs(f(L+t0-d,l)-f(R+t0-d,r))!==2*Math.min(d,Math.abs(b-2*a)))throw Error('profile');
 return {l,r,a,b,c,t0,m,L,R};
}
const out={};for (const k of [3,7,15,31]){let screened=0,exception=0,actual=0,example;
for(let j=0;j+k+1<g.length;j++){
 const A=g[j],D=g[j+k+1], middle=g.slice(j+1,j+k+1),sides=data(middle);
 let l0=sides[0];const z=check(sides);if(!z)continue;
 screened++;if(z.b===2*z.a)exception++;
 const x=z.l===l0?A:D,y=z.l===l0?D:A;
 if(z.b!==2*z.a&&x-z.L===z.t0-1&&y-z.R===z.t0-1){
  actual++;if(!example)example={start:p[j+1],A,D,middle,l:sides[0],r:sides[1],a:z.a,b:z.b,c:z.c};
 }
}
out[k]={screened,exception,actual,example};}
console.log(JSON.stringify(out,null,2));
