# Twelve primes suffice in the marked width-84 final check

Use the same 2,335 coarse survivors from [the two depth-66 subtrees](https://github.com/eliottcassidy2000/math/blob/e787ebd6942e7a53d771c67220b8fe73c8079247/research/collatz-width84-two-residual-prefix66-subtrees.md) and the [two-old-label final check](https://github.com/eliottcassidy2000/abstract-structures/blob/2ec0cc5ec3ed48023173b57b19c4e33b45956bda/research/collatz-width84-two-prefixes-keep-original-and-dyadic-labels.md). This prices the final prime bank only: prime menu 5 through 769, one common original Pell label and dyadic label across primes, and either three ternary square-coordinate digits or none. No candidate generation, coarse gate or dyadic endpoint guard is changed.

| Final-check rule | First subtree | Second subtree | One joint bank |
|---|---:|---:|---:|
| Three digits may be used on any row | 9 | 11 | **12** |
| Three digits permitted on only the two rows for which the entire zero-digit menu fails | 12 | 14 | **16** |

There are 13 joint optimum 12-prime banks. Among those, the fewest tables that need the ternary mark is **three**, and the minimum number of suffix rows that need to consult it is **eleven** (five on the first and six on the second). Both minima are attained together, by two banks:
`{5,11,17,23,31,73,97,127,193,409,577,769}` and
`{5,11,17,31,73,97,127,193,409,443,577,769}`.
For either, only tables 17,73,577 need the three-digit parameter; on every other table the weaker zero-digit projection suffices. Thus the two indispensable digit rows from the full 134-prime menu are not the same goal as the minimum prime inventory. Restricting the digit consultation to exactly those two rows already forces 16 primes jointly.

## Exact covering reduction

For each surviving suffix and each of the eight compatible pairs of old labels, record the set of primes at which the label fails the local square test. An actual exponent has one such pair at every prime. A bank excludes every suffix in this mask model iff it hits every recorded set. Repeated sets and any set containing another are redundant. Cover the reduced instance by branching on any unmet set, taking a prime from it, then deleting all sets it hits. Singleton constraints are forced. A maximal disjoint subcollection of the remaining sets lower-bounds the remaining number of primes and can safely prune. This is exact, with no assumption that marginal yes/no votes suffice.

For the second table row choose the strong per-prime mask only when the full zero-digit menu has a nonzero intersection. These are exactly the two source rows. For the selective-table optimization, fix a 12-prime optimum, run its weak masks first, and repeat the same covering calculation on the surviving suffix/label pairs, now selecting primes to upgrade. Counting suffix rows with any surviving label gives the number that need the stronger table. The input phase for the stronger table is fixed by the branch prefix; these are lookups, not per-leaf computation of new ternary digits.

## Standalone replay (Node or JavaScript)

The first block uses the two published inverse prefixes and coarse gates. Source notes above supply the proof context of the constants. Then the cover search compares inventories and ternary-table upgrades.

```js
const data=(()=>{
function prefixes(rows,fixed){
 const mod=(x,m)=>(x%m+m)%m;
 function inv(a,m){a=mod(a,m);let u=1n,v=0n,b=m;while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v]}if(a!==1n)throw Error("nonunit");return mod(u,m)}
 const p=127873n,J=3n**20n,P=14755320499n,K=92064214136n,R=2944409909n,dt=3n**23n,M=81n,h=54,l=84,D=16n,F=3n**54n*D*P,ca=27n*(2n**84n+3n**54n),A=8n*J*ca;
 const iv=inv(ca/27n,M),iw=inv(8n,M),O=(P*R-K)/J;

 const E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const orb=(p,n)=>{let a=1%p,b=1%p,out=[];for(let i=0;i<n;i++){out.push(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p]}return out};
 const bank=[[127873,864,4,false,true],[131071,65536,0,false,true],[51199,1024,0,false,true],[82241,41121,4,true,false],[139969,17496,8,false,true]].map(([p,d,k,old,dyad])=>{
  const m=3**k,l=k?6*3**Math.max(0,k-2):1,X=orb(m,l),Y=orb(p,d),sq=new Uint8Array(p);
  for(let i=0;i<p;i++)sq[i*i%p]=1;
  const g1=gcd(l,d),g2=gcd(d,N),g3=gcd(d,131072),gn=gcd(l,N),gs=gcd(l,131072);
  const X0=Array.from({length:g1},()=>[]);
  for(let i=0;i<X.length;i++)X0[i%g1].push(i);
  const map=new Map();
  for(let e=0;e<d;e++)for(const x of X0[e%g1]){
    if(old&&!E.some(y=>y%g2===e%g2&&y%gn===x%gn))continue;
    if(dyad&&!S.some(y=>y%g3===e%g3&&y%gs===x%gs))continue;
    const v=map.get(X[x])??new Set();v.add(BigInt(Y[e]));map.set(X[x],v);
  }
  return {q:BigInt(p),m:BigInt(m),map,sq};
 });
 function test(c,h){
  const H=3n**BigInt(h),F=H*D*P,ca=27n*(2n**84n+H),A=8n*J*ca,co=c-7n*H,n=ca*R+D*co;if(n%dt)return 0;
  if(!co)throw Error('zero carry');let v=0;for(let z=co;!(z&1n);z>>=1n)v++;let ok=false;
  for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){let t=3*k-4,N=t+3,z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z){ok=true;break}let b=0;while(!(z&1n)){b++;z>>=1n}if(b%2===0&&(z*H&((1n<<BigInt(Math.min(3,N-b)))-1n))===1n){ok=true;break}}
  if(!ok)return 0;
  let mask=0;for(let i=0;i<bank.length;i++){
   const {q,m,map,sq}=bank[i],x=m===1n?0:Number(mod((O-P*(n/dt)*inv(ca/27n,m))*inv(8n,m),m));
   const B=ca*K+D*co*P, v=map.get(x);
   if(v&&[...v].some(y=>sq[Number(mod(F*(A*y+B),q))]))mask|=1<<i;
  }return mask;
 }
 return rows.map(({t:[,,,c,w]})=>{
 const C=[];let z=-14n,s=0;C[1]=[z,s];
 for(let i=1;i<w.length;i++){z*=2n;if(w[i]==="1"){z-=3n**BigInt(s);s++}C[i+1]=[z,s]}
 if(z!==BigInt(c)||s!==h||test(z,54)&1)throw Error("fixture");
 const ans=[];
 for(let k=18;k<=18;k++){
  const n=l-k, out=[];
  function dfs(c,j,i,tail){if((fixed&&(j>h||j+l-i<h))||27n*2n**84n>=16n*3n**BigInt(j+l-i))return;if(i===l){out.push([tail,test(c,j),j,c.toString()]);return}
    dfs(2n*c,j,i+1,tail+"0");dfs(2n*c-3n**BigInt(j),j+1,i+1,tail+"1")}
  dfs(...C[n],n,"");ans.push(out);
 }return ans;
 });
}
const v_mod=(v,n)=>(v%n+n)%n;
const v_mul=([u,v],[x,y],p)=>[v_mod(u*x+6n*v*y,p),v_mod(u*y+v*x,p)];
const v_pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=v_mul(b,b,p))if(e&1n)z=v_mul(z,b,p);return z;};
const v_U=[5n,2n],v_S=[1n,1n];
function v_ballot(x,h){
 const M=3n**BigInt(h),W=v_pow(v_U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=v_mul(v_S,v_pow(v_U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(v_mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,v_J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=v_mul(z,v_J,M),cand=[z,z1,v_mul(z1,v_J,M)];
   const a=cand.findIndex(v=>!v_mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;v_J=v_pow(v_J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const v_P=14755320499n,v_J=3n**20n,v_K=92064214136n,v_R=2944409909n;
const v_E=[4920977179n,13043710528n,5666050279n,12298637428n];
const v_ES=[23573n,64920n,89109n,130456n];
const v_gcd=(a,b)=>b?v_gcd(b,a%b):a;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('v_inv');return v_mod(u,m);};
function v_classes(t){
 const [j,l,h,c,w,k,caa,coo]=t, ca=BigInt(caa),co=BigInt(coo), H=3n**BigInt(h),D=2n**BigInt(j),g=BigInt(2*Math.floor(j/3)+j%3),Q=3n**(BigInt(h)-g-20n);
 const dt=v_J*3n**g;if((ca*v_R+D*co)%dt)throw Error('census');
 const z=v_mod(-(ca*v_R+D*co)/dt*v_inv(ca/3n**g,Q),Q);
 const x=v_mod(((v_P*v_R-v_K)/v_J+v_P*z)*v_inv(8n,Q),Q);
 return [D*H*v_P,8n*v_J*ca,ca*v_K+D*co*v_P,v_ballot(x,Number(BigInt(h)-g-20n)),x.toString(),Q.toString()];
}

function run(src,H){
const rows=src.split("\n").map(JSON.parse);
const abs=x=>x<0n?-x:x,mod=(x,d)=>((x%d)+d)%d;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let r=a%b;a=b;b=r}return a};
const inv=(a,m)=>{let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("inv");return mod(x,m)};
function crt(a,m,b,n){const g=gcd(m,n);if((b-a)%g)return null;const nn=n/g,M=m*nn;return [mod(a+m*mod((b-a)/g*inv(m/g,nn),nn),M),M]}
const configs=rows.map(r=>{let [F,A,B]=[r.F,r.A,r.B].map(BigInt);
 const phases=r.compatible.map(([a,m,b,c])=>crt(...crt(BigInt(a),BigInt(m),BigInt(b),14755320498n),BigInt(c),131072n));const M=phases[0][1];if(!phases.every(z=>z[1]===M))throw Error("M");return {F,A,B,M,phases:[...new Set(phases.map(z=>z[0]))]};
});
const isComp=new Uint8Array(H+1);for(let i=2;i*i<=H;i++)if(!isComp[i])for(let j=i*i;j<=H;j+=i)isComp[j]=1;
const mathPow=(a,k,p)=>{let r=1;for(;k;k>>=1,a=a*a%p)if(k&1)r=r*a%p;return r};
let first=[null,null],firstCommon=null,vetoCount=[0,0],joint=[],points={};
for(let p=5;p<=H;p++)if(!isComp[p]){
 const d=p+(mathPow(6,(p-1)/2,p)===1?-1:1);
 const mul=([a,b],[c,e])=>[(a*c+6*b*e)%p,(a*e+b*c)%p];
 const pow=k=>{let v=[1,0],x=[5,2];for(;k;k>>=1,x=mul(x,x))if(k&1)v=mul(v,x);return v};
 const half=pow(d/2);const D=half[0]===p-1&&half[1]===0?d/2:d;
 let ok=0; const out=[];
 for(let i=0;i<configs.length;i++){
  const {F,A,B,M,phases}=configs[i],P=BigInt(p),g=Number(gcd(BigInt(D),M));
  const f=Number(mod(F,P)),a=Number(mod(A,P)),b=Number(mod(B,P));
  const rs=[...new Set(phases.map(s=>Number(s%BigInt(g))))];let local=true,steps=0,seen=[];
  const step=pow(g);
  outer:for(const s of rs){let z=mul([1,1],pow(s));for(let e=s;e<D;e+=g,z=mul(z,step)){
    const v=f*((a*z[1]%p*z[1]%p+b)%p)%p;steps++;if(!v||mathPow(v,(p-1)/2,p)===1){local=false;break outer}seen.push([e,v]);
  }}
  if(local){ok|=1<<i;vetoCount[i]++;first[i]??=[p,d,D,g,rs,steps,seen];}
  out.push({i,g,rs,steps,local,seen:local?seen:[]});
 }
 if(ok===3){firstCommon??=p;joint.push(p);}
 if([82241,139969].includes(p)||ok)points[p]={D,out};
}
return {config:configs.map(z=>[z.M.toString(),z.phases.map(String)]),first,firstCommon,vetoCount,joint,points};
}
const R=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];
const q=prefixes(R,false);
const rows=q.flatMap((x,i)=>x.at(-1).filter(z=>z[1]===31).map(([w,m,h,c])=>{
 const l=84,ca=27n*(2n**84n+3n**BigInt(h)),co=BigInt(c)-7n*3n**BigInt(h);
 const t=[4,l,h,c,R[i].t[4].slice(0,l-w.length)+w,7,String(ca),String(co)], [F,A,B,H]=v_classes(t);
 return {t,i,F:String(F),A:String(A),B:String(B),compatible:H.flatMap(([a,m])=>v_E.flatMap(z=>v_ES.filter(f=>a%6n===z%6n&&(z-f)%2n===0n).map(f=>[String(a),String(m),String(z),String(f)])))};
}));
const gcd=(a,b)=>b?gcd(b,a%b):a;
const eq=(a,m,b,n)=>(a-b)%gcd(m,n)===0;
const E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498,L=131072;
const orbit=(p)=>{let a=1%p,b=1%p,v=[];do{v.push(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}while(a!==1%p||b!==1%p);return v;};
const primes=Array.from({length:765},(_,i)=>i+5).filter(p=>{for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;});
const orb3=[null,...Array.from({length:6},(_,i)=>orbit(3**(i+1)))];
const pairs=E.flatMap(r=>S.filter(s=>eq(r,N,s,L)).map(s=>[r,s]));
function masks(p,x){
 const y=orbit(p),d=y.length, W=Array.from({length:5},()=>new Map());
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 const can=Array.from({length:5},(_,k)=>k?orb3[k].map((v,t)=>[v,t]).filter(z=>z[0]===Number(x%(3n**BigInt(k)))).map(z=>z[1]):[]);
 for(let e=0;e<d;e++)for(let i=0;i<pairs.length;i++){
  const [r,s]=pairs[i];
  if(!eq(e,d,r,N)||!eq(e,d,s,L))continue;
  for(let k=0;k<=4;k++){
    if(k&& !can[k].some(t=>{const g=orb3[k].length;return eq(t,g,e,d)&&eq(t,g,r,N)&&eq(t,g,s,L);}))continue;
    W[k].set(y[e],(W[k].get(y[e])??0)|(1<<i));
  }
 }
 return {p,pb:BigInt(p),W:W.map(w=>[...w]),sq};
}
const X=[589n,391n], B=X.map(x=>primes.map(p=>masks(p,x)));

const M=[];
for(const row of rows){
 const i=row.i,[F,A,C]=[row.F,row.A,row.B].map(BigInt);
 const u=B[i].map(({p,pb,W,sq})=>{const aa=Number(v_mod(F*A,pb)),bb=Number(v_mod(F*C,pb));return [0,3].map(k=>{let a=0;for(const [y,m] of W[k])if(sq[(aa*y+bb)%p])a|=m;return a;});});
 M.push({i,w:row.t[4].slice(-18),h:row.t[2],u});
}
return {M,primes,pairs};
})();
const {M,primes:P}=data;

const lsb=x=>x&-x;
function bits(x){const v=[];for(;x;x^=lsb(x))v.push(lsb(x));return v;}
function core(M,P,mode,jcap=P.length){
 const R=new Map(),X=P.slice(0,jcap);
 for(const r of M){
  const tern=r.u.reduce((a,b)=>a&b[0],255);
  const k=mode===1||mode===2&&tern!==0?1:0;
  for(let j=0;j<8;j++){
   let m=0n;for(let i=0;i<X.length;i++)if(!(r.u[i][k]>>j&1))m|=1n<<BigInt(i);
   if(!R.has(m))R.set(m,[r.i,r.w,j,k]);
  }
 }
 return compress([...R.keys()]);}
function compress(a){
 const X=[...new Set(a)].map(x=>[x,bits(x).length]).sort((a,b)=>a[1]-b[1]),D=[];
 for(const [x] of X)if(!D.some(y=>(x&y)===y))D.push(x);return D;
}
function opt(D,P,all=false){
 if(D[0]===0n)return {min:null};const rank=new Map(P.map((p,i)=>[1n<<BigInt(i),p]));let best=Infinity,sol=new Set(),calls=0;
 const mem=new Map();
 function visit(a,L){
  calls++;
  let f=0n;for(const x of a)if(lsb(x)===x)f|=x;
  L|=f;a=a.filter(x=>!(x&f));let n=bits(L).length;
  if(!a.length){if(n<best){best=n;sol.clear();}if(n===best)sol.add(L);return;}
  if(n>=best)return;
  let S=0n,low=0;for(const x of a)if(!(S&x)){S|=x;low++;}if(n+low>best)return;
  if(!all){const k=a.join();if(mem.has(k)&&mem.get(k)<=n)return;mem.set(k,n);}
  const w=a[0];const c=bits(w).map(p=>[p,a.filter(x=>!(x&p))]).sort((x,y)=>x[1].length-y[1].length);
  for(const [p,r] of c)visit(r,L|p);
 }
 visit(D,0n);
 return {min:best,banks:[...sol].map(s=>bits(s).map(b=>rank.get(b))),calls,core:D.length};
}

const regions=[M,M.filter(x=>!x.i),M.filter(x=>x.i)];
const base=regions.map(x=>opt(core(x,P,1),P,true));
const lean=regions.map(x=>opt(core(x,P,2),P,true));
if(M.length!==2335||base.map(x=>x.min).join()!=="12,9,11"||lean.map(x=>x.min).join()!=="16,12,14"||base[0].banks.length!==13)throw Error("bank census");
const extra=[];
for(const b of base[0].banks){
 const idx=b.map(p=>P.indexOf(p)),G=[];
 let heavy=0;
 for(const r of M){let live=255;for(const i of idx)live&=r.u[i][0];if(!live)continue;heavy++;
  for(let j=0;j<8;j++)if(live>>j&1){
   let q=0n;for(let i=0;i<idx.length;i++)if(!(r.u[idx[i]][1]>>j&1))q|=1n<<BigInt(i);
   G.push(q);
  }
 }
 extra.push({b,heavy,...opt(compress(G),b,true)});
}
if(Math.min(...extra.map(a=>a.heavy))!==11||Math.min(...extra.map(a=>a.min))!==3||
 extra.filter(a=>a.heavy===11&&a.min===3).length!==2)throw Error("selective minima");
console.log({base,lean,extra});
```

This does not prove a larger inverse cutoff, nor a global width-84 exclusion. It prices an existing marked finite mask test.
