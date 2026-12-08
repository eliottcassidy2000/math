// Exact checks for simplex/SPC ledgers.
function fail(b,m){if(!b)throw Error(m)}
const N=200000,cache=new Map();
function vals(d){if(cache.has(d))return cache.get(d);const a=[0];let v=1n;for(let j=1;v<=BigInt(N);j++){a.push(Number(v));v=v*BigInt(j+d)/BigInt(j)}cache.set(d,a);return a}
function first(r){let a=new Uint8Array(N+1);a[0]=1;for(const d of r){const z=vals(d), b=new Uint8Array(N+1);
 for(let i=0;i<=N;i++)if(a[i])for(const q of z){if(i+q>N)break;b[i+q]=1}a=b}
 for(let i=1;i<=N;i++)if(!a[i])return i;return null;
}
const gaps=[[2,3,6],[2,3,12,12],[2,3,12,18,36],[2,3,6,18,36]].map(first);
fail(JSON.stringify(gaps)===JSON.stringify([61,10343,null,null]),"simplex gaps");
const sols=[];
for(let u=0;u<=2;u++)for(let v=0;v<=9;v++)for(let w=0;w<=10;w++)
 if(854*u+183*v+168*w===1708)sols.push([u,v,w]);
fail(JSON.stringify(sols)===JSON.stringify([[2,0,0]]),"SPC split");
// D8 normal form r^i s^j (i mod 4, j mod 2), crossed with C9.
const e=[0,0,0],g=[[0,1,0],[0,0,3],[1,1,3],[2,0,1],[3,0,2]];
function mul([i,j,t],[a,b,u]){return [(i+(j?-a:a)+4)%4,(j+b)%2,(t+u)%9]}
function ord(x){let y=e,j=0;do{y=mul(y,x);j++}while(y.some(Boolean));return j}
fail(JSON.stringify(g.map(ord))===JSON.stringify([2,3,6,18,36]),"branch order");
fail(g.reduce(mul,e).every(x=>x===0),"branch product");
const generated=[e], seen=new Set([String(e)]);
for(let i=0;i<generated.length;i++)for(const x of g){const y=mul(generated[i],x),t=String(y);if(!seen.has(t)){seen.add(t);generated.push(y)}}
fail(seen.size===72,"not generated");
console.log({gaps,sols,group:seen.size});
