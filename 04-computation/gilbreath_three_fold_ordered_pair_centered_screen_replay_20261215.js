const N=100000,s=new Uint8Array(N),P=[];for(let p=2;p<N;p++)if(!s[p]){if(p>2)P.push(p);for(let z=p*p;z<N;z+=p)s[z]=1}
const z=P.slice(1).map((a,i)=>(a-P[i])/2);
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
function reg(i,t){let a=z[i],b=a,g=0,w=0;for(let j=0;j<=t;j++){let u=z[i+j];a=Math.min(a,u);b=Math.max(b,u);g=gcd(g,u-z[i]);if((j&t)===j)w^=u;}if(!g)return new Set([0]);let q=g;while(q%2===0)q/=2;let v=(Math.floor(w/(g/q))%2)*g;let S=new Set;for(;v<=b-a;v+=2*g)S.add(v);return S}
const results={count:0,strict:0,cap:0,binary:0,zero:0,w:null,bw:null};
const add=(U,V,W,H)=>{for(const u of U)for(const v of V){const d=Math.abs(u-v);if(H.has(d))W.add(d)}};
const A1=(X,b,w,F,G)=>{const o=new Set;for(const x of X){const a=Math.abs(x-b),r=Math.abs(a-w);if(F.has(a)&&G.has(r))o.add(r);}return o;}
for(let k=5;k<=12;k++)for(let i=0;i<z.length-k;i++){
 const l=[0,1,2,3].map(t=>reg(i+t,k-3)),p=[0,1,2].map(t=>reg(i+t,k-2)),r=[0,1].map(t=>reg(i+t,k-1)),H=reg(i,k),exact=new Set,old=new Set,pool=new Map;
 for(const b of l[1])for(const c of l[2]){
  const w=Math.abs(b-c);if(!p[1].has(w))continue;
  const L=A1(l[0],b,w,p[0],r[0]),R=A1(l[3],c,w,p[2],r[1]);
  add(L,R,exact,H);if(!pool.has(w))pool.set(w,[new Set,new Set]);let [u,v]=pool.get(w);
  for(const x of L)u.add(x);for(const x of R)v.add(x);
 }
 for(const [u,v] of pool.values())add(u,v,old,H);
 results.count++;if(exact.size<old.size){
  results.strict++;const a=Math.max(...exact),b=Math.max(...old);if(a<b)results.cap++;
  if(!exact.has(0)&&old.has(0))results.zero++;
  if(!results.w||a<=1&&b>1){const w={k,i,primes:P.slice(i,i+k+2),exact:[...exact],old:[...old],l:l.map(x=>[...x]),p:p.map(x=>[...x]),r:r.map(x=>[...x])}; if(!results.w)results.w=w;if(a<=1&&b>1&&!results.bw)results.bw=w;}
  if(a<=1&&b>1)results.binary++;
 }
}
console.log(results);