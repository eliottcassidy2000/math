
const cores=[[0,1,11,19,7,31,63],[0,1,11,19,71,31,47],[0,1,3,23,71,31,47],[0,1,11,19,103,15,47]];
function dp(a){let n=a.length,b=(1<<n)-1,v=new Int32Array((b+1)*n);for(let i=0;i<n;i++)v[(1<<i)*n+i]=1;for(let s=1;s<=b;s++)for(let t=s;t;t&=t-1){let l=t&-t,i=31-Math.clz32(l),u=v[s*n+i];for(let m=a[i]&~s;m;m&=m-1){let w=m&-m,j=31-Math.clz32(w);v[(s|w)*n+j]+=u;}}return v.slice(b*n).reduce((x,y)=>x+y,0);}
function board(core,tag,x,y){let X=x?x.toString(2):"",Y=y?y.toString(2).split("").reverse().map(b=>b==="0"?1:0).join(""):"";let n=X.length+Y.length+8, z=n-1;let V=[];for(let i=0;i<z;i++){let val=0;for(let j=0;j<z;j++){if(i===j)continue;if(i>=X.length&&i<X.length+7&&j>=X.length&&j<X.length+7){if(core[i-X.length]>>(j-X.length)&1)val|=1<<j;}else if(j>i)val|=1<<j;}const out=i<X.length?+X[i]:i<X.length+7?tag>>(i-X.length)&1:+Y[i-X.length-7];if(!out)val|=1<<z;V.push(val);}
V.push(((1<<z)-1)^V.reduce((s,v,i)=>s|((v>>z&1)<<i),0));return V;}
function f(y){if(y===0)return 0;let v=Math.floor(y/2);return f(v)+(y%2===0?v+(v%2):0);}

const tripling=[[9,16,91,273,{"j":1,"m":19,"x":1,"y":0}],[35,61,1261,3783,{"j":2,"m":14,"x":8,"y":0}],[132,229,17557,52671,{"j":3,"m":10,"x":9,"y":5}],[494,856,244531,733593,{"j":2,"m":63,"x":7,"y":123}],[1845,3196,3405871,10217613,{"j":3,"m":85,"x":10,"y":953}],[6887,11929,47437657,142312971,{"j":2,"m":39,"x":9,"y":19667}],[25704,44521,660721321,1982163963,{"j":2,"m":94,"x":4,"y":550198}]];
const forks=[[19,[19],[1,19,0,0],[0,39,4,0]],[9919,[7,13,109],[3,117,6,4],[3,52,6,31]],[227701,[109,2089],[0,102,13,85],[2,17,6,1006]],[119997901,[19,631,10009],[2,65,13,35395],[3,40,14,174705]],[2754724519,[19,631,229771],[3,75,12,656427],[1,100,12,4526000]]];
const seven=[[0,2,1,7,null,null],[11,30,133,931,{"j":0,"m":39,"x":4,"y":0},{"j":1,"m":21,"x":7,"y":0}],[183,485,33673,235711,{"j":3,"m":68,"x":8,"y":11},{"j":2,"m":117,"x":9,"y":94}],[2924,7737,8552701,59868907,{"j":2,"m":25,"x":11,"y":2939},{"j":2,"m":40,"x":12,"y":18728}],[1,4,3,21,{"j":0,"m":0,"x":0,"y":0},null],[25,67,651,4557,{"j":0,"m":29,"x":11,"y":0},{"j":1,"m":94,"x":8,"y":1}],[406,1075,165243,1156701,{"j":3,"m":38,"x":7,"y":66},{"j":3,"m":46,"x":6,"y":531}],[6478,17140,41970963,293796741,{"j":0,"m":64,"x":12,"y":17483},{"j":2,"m":92,"x":4,"y":246734}],[3,9,13,91,{"j":0,"m":13,"x":0,"y":0},{"j":1,"m":19,"x":1,"y":0}],[56,149,3193,22351,{"j":2,"m":123,"x":10,"y":1},{"j":3,"m":20,"x":11,"y":5}],[900,2382,810901,5676307,{"j":2,"m":32,"x":10,"y":307},{"j":1,"m":16,"x":12,"y":1390}],[14351,37970,205965553,1441758871,{"j":3,"m":88,"x":12,"y":48636},{"j":2,"m":63,"x":12,"y":441101}]];
const extra=[[758,575323,82189,{"j":2,"m":54,"x":9,"y":33}],[262049,68669940451,9809991493,{"j":1,"m":46,"x":10,"y":2762663}],[977,955507,136501,{"j":3,"m":122,"x":5,"y":69}]];
function profile(j,m){
  const h=dp(cores[j]),a=(x,y)=>dp(board(cores[j],m,x,y));
  const k=a(0,0), t=(a(2,0)-k-2*h)/2,c=(a(0,2)-k-2*h)/2;
  return {h,k,t,c,q:a(1,1)-a(0,1)-a(1,0)+k,r:a(1,0)-k-t,e:a(0,1)-k-c};
}
function height(j,m,x,y){
  const p=profile(j,m);
  return p.h*(f(x)+f(y))+p.q*x*y+p.t*x+p.c*y+p.r*(x%2)+p.e*(y%2)+p.k;
}
function eq(a,b){if(a!==b)throw new Error(a+" != "+b);}
function N(q){return q*q+q+1;}
for(const [q,Q,d,u,v] of tripling){
  eq(N(q),d);eq(N(Q),u);eq(3*d,u);eq(height(v.j,v.m,v.x,v.y),d);
}
for(const [q,Q,d,u,v,w] of seven){
  eq(N(q),d);eq(N(Q),u);eq(7*d,u);
  if(v)eq(height(v.j,v.m,v.x,v.y),d);
  if(w)eq(height(w.j,w.m,w.x,w.y),u);
}
for(const [p,fs,v,w] of forks){eq(fs.reduce((x,y)=>x*y,1),p);eq(height(...v),p);eq(height(...w),7*p);}
for(const [q,D,p,w] of extra){eq(D,N(q));eq(D,7*p);eq(height(w.j,w.m,w.x,w.y),p);}
eq(height(0,12,1,4),1069);
for(const p of [1069,82189,136501,9809991493])for(let j=2;j*j<=p;j++)if(!(p%j))throw new Error("composite: "+p);
for(const k of [1,2,3,4]){
  const B=2**k;
  eq(dp(board(cores[2],90,9*B-1,B-1)),N(48*B-10));
}
console.log("All primitive-height witness checks passed.");
