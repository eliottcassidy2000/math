# Width 84: both depth-66 subtrees of the width-83 residuals are empty

Take the first 66 moves of either width-83 residual tape from the [fixed-ascent census](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md). At landing 4, **no width-84 completion with either prefix gives a third fresh raw-square join from below**, for any final odd count or rung covered by the fixed-pair setup. This closes exactly two subtrees, not the full width-84 census. The (32,32) pair still survives.

There are **63,004** formal slope-eligible 18-move completions on each prefix. Indeed each has 43 odd inverses fixed and width 84 requires at least 54, so the count is the sum of the binomial coefficients from 11 through 18. The exact 2-adic rung guard and the [five short projective carry gates](https://github.com/eliottcassidy2000/math/blob/0c1685e7d264edcb0bf90d52e3b75754a28a19c1/research/collatz-width83-common-prime-prefix-78-and-73.md) leave **1,192 and 1,143** respectively. The full shared-exponent test rejects all **2,335** using primes at most **769**. The unique row whose first veto in that scan is 769 also has the shared original Pell, ternary word and dyadic marks kept on a single exponent.

The coarse gates use necessary low marks only. The second stage reinstates the full ternary word phase via the [published local lift](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md), combines it with the original and dyadic marks by CRT, then projects the combined congruences to each finite Pell clock. If the norm-group half turn is minus one the endpoint sees only its square and can use the halved clock. For example the even child of the first complete residual word passes all five coarse gates at width 84, but its exact compatible exponents at prime 7 reject it. Thus reusing a closed width-83 leaf verdict would not have been a justified way to prune this subtree.

## Exact replay

The last expression returns the enumeration ledger (print or inspect it in the JavaScript runner). Expected ledger: `{"lens":[[63004,1192],[63004,1143]],"hist":{"5":613,"7":248,"11":680,"13":36,"17":349,"19":182,"23":2,"31":61,"37":2,"41":5,"43":9,"47":1,"53":1,"67":3,"71":1,"73":35,"79":4,"83":2,"89":4,"97":25,"107":36,"109":1,"127":8,"131":1,"151":7,"163":12,"193":1,"379":1,"433":1,"461":1,"577":2,"769":1},"open":[]}`.

```js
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
const out=run(rows.map(x=>JSON.stringify(x)).join("\n"),1000);
const hist={};out.first.forEach(x=>hist[x?.[0]??"open"]=(hist[x?.[0]??"open"]??0)+1);
const cuts=out.first.map((x,i)=>[rows[i].i,rows[i].t[4].slice(-18),x?.[0]??null]);
({lens:q.map(z=>[z.at(-1).length,z.at(-1).filter(y=>y[1]===31).length]),hist,open:cuts.filter(x=>!x[2])});
```
