"use strict";

const cores=[[0,1,11,19,7,31,63],[0,1,11,19,71,31,47],[0,1,3,23,71,31,47],[0,1,11,19,103,15,47]];
function dp(a){let n=a.length,b=(1<<n)-1,v=new Int32Array((b+1)*n);for(let i=0;i<n;i++)v[(1<<i)*n+i]=1;for(let s=1;s<=b;s++)for(let t=s;t;t&=t-1){let l=t&-t,i=31-Math.clz32(l),u=v[s*n+i];for(let m=a[i]&~s;m;m&=m-1){let w=m&-m,j=31-Math.clz32(w);v[(s|w)*n+j]+=u;}}return v.slice(b*n).reduce((x,y)=>x+y,0);}
function board(core,tag,x,y){let X=x?x.toString(2):"",Y=y?y.toString(2).split("").reverse().map(b=>b==="0"?1:0).join(""):"";let n=X.length+Y.length+8, z=n-1;let V=[];for(let i=0;i<z;i++){let val=0;for(let j=0;j<z;j++){if(i===j)continue;if(i>=X.length&&i<X.length+7&&j>=X.length&&j<X.length+7){if(core[i-X.length]>>(j-X.length)&1)val|=1<<j;}else if(j>i)val|=1<<j;}const out=i<X.length?+X[i]:i<X.length+7?tag>>(i-X.length)&1:+Y[i-X.length-7];if(!out)val|=1<<z;V.push(val);}
V.push(((1<<z)-1)^V.reduce((s,v,i)=>s|((v>>z&1)<<i),0));return V;}
function f(y){if(y===0)return 0;let v=Math.floor(y/2);return f(v)+(y%2===0?v+(v%2):0);}


function census(n){
 let swaps=[];
 const E=n*(n-1)/2, N=2**E, a=new Uint32Array(N/32<1?1:N/32);
 const edge=(i,j)=>j*(j-1)/2+i;
 for(let i=0;i<n-1;i++){let m=0,h=0;for(let k=0;k<i;k++)m|=1<<edge(k,i);for(let k=i+2;k<n;k++)h|=1<<edge(i,k);swaps.push([m,h,i,1<<edge(i,i+1)]);}
 let seq=[],p=Array.from({length:n},(_,i)=>i), pos=p.slice(),dir=p.map(()=>-1);
 for(;;){let m=-1;for(let x=n-1;x>=0;x--){let j=pos[x]+dir[x];if(j>=0&&j<n&&p[j]<x){m=x;break}}if(m<0)break;const i=pos[m],j=i+dir[m],y=p[j];p[i]=y;p[j]=m;pos[m]=j;pos[y]=i;for(let x=m+1;x<n;x++)dir[x]=-dir[x];seq.push(Math.min(i,j));}
 const M=seq.map(i=>swaps[i]), m0=new Int32Array(M.map(x=>x[0])),m1=new Int32Array(M.map(x=>x[1])),sh=new Int32Array(M.map(x=>x[2])),fl=new Int32Array(M.map(x=>x[3]));
 let spine=0;for(let i=0;i<n-1;i++)spine|=1<<edge(i,i+1);
 const hist={};let cc=0;
 for(let start=0;start<N;start++){if(a[start>>>5]&(1<<(start&31)))continue;let lab=0,til=0,b=start,steps=seq.length;
 for(let j=0;;j++){let off=b>>>5,mask=1<<(b&31);if(!(a[off]&mask)){a[off]|=mask;lab++;if((b&spine)===spine)til++;}
 if(j===steps)break;let u=(b^(b>>>sh[j]))&m0[j],v=(b^(b>>>1))&m1[j];b^=u^(u<<sh[j])^v^(v<<1)^fl[j];}
 let H=til*(steps+1)/lab;if(!Number.isInteger(H)||H%2!==1)throw Error('bad');let h=hist[H]??=[0,0,0,start];h[0]+=lab;h[1]++;h[2]+=til;cc++;}
 return hist;
}

const expected=[[8,2,2,2,3],[64,4,8,3,5],[1024,12,64,7,15],[32768,56,1024,19,45],[2097152,456,32768,77,189],[268435456,6880,2097152,320,661]];
const rows={"611":{"H":13,"mask":81,"z":192,"arcs":[274,264,259,261,270,287,63,127,192]},"615":{"H":19,"mask":1032,"z":196,"arcs":[296,257,3,262,271,286,63,127,196]},"617":{"H":25,"mask":1105,"z":204,"arcs":[306,264,3,5,270,286,63,127,204]},"619":{"H":25,"mask":1105,"z":129,"arcs":[50,264,259,261,270,286,319,127,129]},"623":{"H":43,"mask":3152,"z":170,"arcs":[304,41,259,5,270,28,319,127,170]},"625":{"H":19,"mask":1032,"z":216,"arcs":[296,257,259,6,15,286,63,127,216]},"635":{"H":29,"mask":1157,"z":136,"arcs":[290,276,257,7,269,286,319,127,136]},"647":{"H":43,"mask":3152,"z":177,"arcs":[48,297,259,261,14,28,319,127,177]},"655":{"H":17,"mask":1024,"z":192,"arcs":[288,257,259,263,271,286,63,127,192]}};
function assert(v){if(!v)throw new Error("replay failed")}
if(!process.argv.includes("--quick"))for (let n=3;n<=8;n++){
 const h=census(n), es=Object.entries(h), M=+es.at(-1)[0];
 const total=[0,0,0];for(const [,v] of es)for(let j=0;j<3;j++)total[j]+=v[j];total.push(es.length,M);
 assert(total.every((v,j)=>v===expected[n-3][j]));
 const holes=Array.from({length:(M+1)/2},(_,i)=>2*i+1).filter(d=>d!==7&&d!==21&&!h[d]);
 if(n===8)assert(holes.toString()===Object.keys(rows).toString());
 console.log(n,total,"holes other than 7 and 21",holes);
}
for(const [h,t] of Object.entries(rows))assert(dp(t.arcs)===+h);
const start=[80,1,259,263,270,31,318,127,163], end=[80,1,259,263,270,31,62,127,227];
const S=[0,0,0,0];
function orders(xs,used){if(xs.length===9){let p=1,q=1;for(let i=0;i<8;i++){p&=start[xs[i]]>>xs[i+1]&1;q&=end[xs[i]]>>xs[i+1]&1}S[2*p+q]++;return;}
for(let j=0;j<9;j++)if(!(used>>j&1)){xs.push(j);orders(xs,used|1<<j);xs.pop();}}
orders([],0);assert(S.toString()==="362196,67,65,552");
for(let k=1;k<=3;k++){const B=2**k;
 assert(dp(board(cores[0],36,2*B,3*B-1))===1152*B*B+144*B+5);
 assert(dp(board(cores[2],123,4*B,B))===1024*B*B+384*B+37);
}
console.log("Nine minimum-order witnesses, signed edge flip and both Gaussian rails checked.");