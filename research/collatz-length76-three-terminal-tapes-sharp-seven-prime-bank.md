# Seven prime clocks are optimal on the three length-76 terminal tapes

This prices the three terminal landing-4 tapes in [Hardy's independent length-76 replay](https://github.com/eliottcassidy2000/math/blob/09f4a2928d7b4a23a5300f0058fe5c9f5439e673/research/collatz-third-square-join-exclusion-76-landing-four-closed.md). It does not price the different 37-tape ledger, extend the inverse-depth cutoff, or require a multiplication-table seam.

The [shared-exponent join](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md) reduces Hardy's late individual veto primes 3457, 3457, 3583 to joint ceilings 79, 83, 83. To price a reusable bank, use the same selected primes on all three tapes, with the full arithmetic base rows recomputed for each tape, and enumerate subsets of the 21 primes from 5 through 83. Seven suffice: **13, 29, 43, 59, 71, 79, 83**. Seven are necessary even when each of the selected primes is read modulo its square. There are exactly five optimal banks at field precision and six at square precision; the new one is **7, 13, 29, 59, 71, 79, 83**.

By monotonicity it suffices to check six-element subsets (54,264); the replay also shows counts for all smaller bank sizes. Modulo p, if the projective return period is d then the Pell matrix to that power is ±I: the seed 1+√6 is a unit except at 5, and at 5 the matrix squared is −I directly. Thus pd is a safe square-value period mod p². Intersect each square mask with the actual base congruence and use CRT to join the masks. Private digits can be projected out only after imposing the base class and retaining all residues on pairwise gcds. A surviving mask certifies local compatibility, not an integral square.

## Replay

Run the following with Node. The code inherits the arithmetic base-row reconstruction and CRT routine from [Gauss’s length-72 replay](https://github.com/eliottcassidy2000/math/blob/219c732aa8bad022c0f6ce8e22df840646080876/research/gauss-collatz-length72-veto-sharp-71-common-exponent-ceiling.md). Each row of the output gives the subset size, then the counts rejecting tape one, tapes one and two, and all three, then the simultaneous banks.

```js
const ts=[[4,76,49,"-2262052085245847425639467","0011100011111110000110110110110110101111011011110111010110110110101110010111",7,"8501144209826360031248913","-3937147389860170132770048"],[4,76,49,"-1697755171227636316000383","0011100011111110000110110110110110101111111100110010010101011111011111101011",7,"8501144209826360031248913","-3372850475841959023130964"],[4,76,49,"-1986666644120568792996735","0011101011111110001011011011011000100111100110101111110011011111011011101011",7,"8501144209826360031248913","-3661761948734891500127316"]];


const J=3n**20n,R=2944409909n,K=92064214136n,P=14755320499n,offset=P*R-K;
const mod=(x,m)=>(x%m+m)%m;
const inv=(x,m)=>{let a=mod(x,m),b=m,u=1n,v=0n;while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v];}if(a!==1n)throw Error('inverse');return mod(u,m);};
const pp=(p,e)=>p**BigInt(e),powmod=(a,b,p)=>{let z=1n;for(a=mod(a,p);b;b>>=1n,a=a*a%p)if(b&1n)z=z*a%p;return z;};
const primes=Array.from({length:10003},(_,i)=>i).filter(i=>i>2&&i%2&&Array.from({length:Math.floor(Math.sqrt(i))-2},(_,d)=>d+3).every(d=>i%d));
function tri(d,h,g,a,b){
 const e=h-g-20;
 if(e<=0)return true;
 const H=pp(3n,e),t=mod((-a*R-b)/pp(3n,20+g)*inv(a/pp(3n,g),H),H);
 let q=mod((offset/J+P*t)*inv(8n,H),H),v=0;
 if(!q)return true;
 while(q%3n===0n){q/=3n;v++;}
 return !(v%2)&&q%3n===1n;
}
const factors=new Map();
function getFactors(l,h){
 const key=l+','+h;if(factors.has(key))return factors.get(key);
 let n=pp(2n,l)+pp(3n,h),fs=[];
 for(let x of primes){if(x===3)continue;let p=BigInt(x);if(n%p)continue;let e=0;while(n%p===0n){e++;n/=p;}fs.push([p,e]);}
 if(l===51&&h===33)fs.push([308219n,1],[3620273887n,1]); factors.set(key,fs);return fs;
}

const mul=([u,v],[x,y],p)=>[mod(u*x+6n*v*y,p),mod(u*y+v*x,p)];
const pow=(a,n,p)=>{let r=[1n,0n];for(;n;n>>=1n,a=mul(a,a,p))if(n&1n)r=mul(r,a,p);return r;};
const unit=[5n,2n],S=[1n,1n],key=x=>x.join(',');

const n0=P-1n;
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
function assert(x){if(!x)throw Error("certificate check failed");}
function prime(p){if(p<2n)return false;for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return true;}
const divs=[2n,3n,1523n,1614721n];
assert(prime(P)&&divs.every(prime)&&divs.reduce((x,y)=>x*y,1n)===n0);
assert(key(pow(unit,n0,P))==="1,0"&&divs.every(p=>key(pow(unit,n0/p,P))!=="1,0"));
const st=E.map(e=>mul(S,pow(unit,e,P),P));
assert(new Set(st.map(key)).size===4&&st.every(([u,v])=>v*v%P===7090758744n&&u!==0n));
assert([308219n,3620273887n].every(prime));
const M2=2n**18n,Ms=131072,SS=mod(-K/8n*inv(J,M2),M2),ES=[];
for(let i=0,x=S;i<Ms;i++,x=mul(x,unit,M2))if(x[1]*x[1]%M2===SS)ES.push(i);
assert(ES.join() === '23573,64920,89109,130456');
assert(key(pow(unit,BigInt(Ms),M2))==='1,0');
const gd=(a,b)=>b?gd(b,a%b):a;

const bank=[];
for(let z of primes){if(z===3||z>3000)continue;const p=BigInt(z);
 let x=S,d=0, rows=[];const sq=new Uint8Array(z);
 for(let i=0;i<z;i++)sq[i*i%z]=1;
 do {rows.push(Number(x[1]*x[1]%p));x=mul(x,unit,p);d++;}while(key(x)!==key(S));
 const g=gd(d,Number(n0)),g2=gd(d,Ms);
 const xs=[...new Set(rows.filter((_,e)=>E.some(r=>Number(r%BigInt(g))===e%g)&&ES.some(r=>r%g2===e%g2)))];
 bank.push([p,z,sq,xs]);
}
bank.sort((a,b)=>a[3].length-b[3].length||a[1]-b[1]);
function check(t){
 const [j,l,h,c,w,k,cas,cos]=t,ca=BigInt(cas),co=BigInt(cos),H=pp(3n,h),D=pp(2n,j),g=Math.floor(j/3)*2+j%3;
 if(!tri(D,h,g,ca,D*co)) return 'T';
 for(const [p,e] of getFactors(l,h)){let n=co,f=0;while(f<e&&n%p===0n){f++;n/=p;}
 if(f<e&&(f%2||powmod(n*H,(p-1n)/2n,p)!==1n))return 'F'+p;}
 const F=H*D*P,U=8n*J*ca,V=ca*K+D*co*P;
 for(const [p,z,sq,xs] of bank){
 const c0=Number(mod(V*F,p)),c1=Number(mod(U*F,p));
 if(!xs.some(x=>sq[(c1*x+c0)%z]))return 'P'+p;
 }
 return 'open';
}

const MOD3=243n, bank3=new Map();
let l3=0;
for(let x=S;;){const q=Number(x[1]*x[1]%MOD3);if(!bank3.has(q))bank3.set(q,[]);bank3.get(q).push(l3++);x=mul(x,unit,MOD3);if(key(x)===key(S))break;}
function test3(t,ub){
 const [j,l,h,c,w,k,cas,cos]=t,ca=BigInt(cas),co=BigInt(cos),H=pp(3n,h),D=pp(2n,j),g=Math.floor(j/3)*2+j%3;
 if(h<20+g+5)return null;
 const dt=pp(3n,20+g),t3=mod(-(ca*R+D*co)/dt*inv(ca/pp(3n,g),MOD3),MOD3),v3=Number(mod((offset/J+P*t3)*inv(8n,MOD3),MOD3)),ES3=bank3.get(v3)||[];
 const F=H*D*P,U=8n*J*ca,V=ca*K+D*co*P;
 for(let z of primes){if(z===3||z>ub)continue;const p=BigInt(z);
 let x=S,d=0,rows=[];const sq=new Uint8Array(z);
 for(let i=0;i<z;i++)sq[i*i%z]=1;
 const c0=Number(mod(V*F,p)),c1=Number(mod(U*F,p));
 do {if(sq[(c1*Number(x[1]*x[1]%p)+c0)%z])rows.push(d);x=mul(x,unit,p);d++;}while(key(x)!==key(S));
 const g1=gd(d,Number(n0)),g2=gd(d,Ms),g3=gd(d,l3),g13=gd(g1,g3);
 const pass=rows.some(e=>ES.some(r=>r%g2===e%g2)&&E.some(r=>Number(r%BigInt(g1))===e%g1&&ES3.some(s=>s%g3===e%g3&&s%g13===Number(r%BigInt(g13)))));
 if(!pass)return z;
 }
 return null;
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


function exactVeto(t, ceiling){
 const [F,A,B,phase]=v_classes(t);
 if(!phase.length)return "phase";
 const same=(a,m,b,n)=>(a-b)%v_gcd(m,n)===0n;
 for(const p of primes){if(p===3||p>ceiling)continue;const P=BigInt(p),sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const d=sq[6%p]?p-1:p+1,D=BigInt(d),g1=Number(v_gcd(D,v_P-1n)),g2=Number(v_gcd(D,131072n));
 const a=Number(v_mod(A*F,P)),b=Number(v_mod(B*F,P));let x=1,y=1,pass=false;
 for(let e=0;e<d;e++){const z=BigInt(e);if(sq[(a*y*y+b)%p]&&phase.some(([s,m])=>same(z,D,s,m)&&v_E.some(r=>same(s,m,r,v_P-1n)&&Number(r%BigInt(g1))===e%g1&&v_ES.some(t=>Number(t%BigInt(g2))===e%g2&&same(s,m,t,131072n)&&same(r,v_P-1n,t,131072n))))){pass=true;break;}[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];}
 if(!pass)return String(p);
 }
 return "open";
}


function crtPair(A,B){let [a,m]=A,[b,n]=B,g=v_gcd(m,n);if((b-a)%g)return null;let q=n/g;if(q===1n)return A;return [v_mod(a+m*v_mod((b-a)/g*v_inv(m/g,q),q),m*q),m*q];}
function getJoint(ph){const set=new Map;
 for(const t of ph)for(const e of v_E){const a=crtPair(t,[e,v_P-1n]);if(!a)continue;
  for(const b of v_ES){let z=crtPair(a,[b,131072n]);if(z)set.set(z.join(),z);}}
 return [...set.values()];
}
const bs=[];
for(const p of primes.concat(13121)){if(p===3)continue;let v=1,u=1,n=0,sq=new Uint8Array(p),V=[];
 for(let k=0;k<p;k++)sq[k*k%p]=1;
 do{V.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];n++;}while(!((u===1&&v===1)||(u===p-1&&v===p-1)));
 bs.push([p,BigInt(p),n,BigInt(n),V,sq,new Map]);
}
const ssCache=new Map;
function fastVeto(t){
 const [F,A,B,ph]=v_classes(t),classes=getJoint(ph);if(!classes.length)return "phase";
 const desc=classes.map(x=>x[1]).join(),gdkey=desc;
 let P=ssCache.get(gdkey);
 if(!P){
  P=bs.map(x=>[x,classes.map(y=>Number(v_gcd(x[3],y[1])))]);
  P.sort((a,b)=>a[0][2]*a[1].reduce((t,g)=>t+1/g,0)-b[0][2]*b[1].reduce((t,g)=>t+1/g,0));
  ssCache.set(gdkey,P);
 }
 const AF=F*A,BF=F*B;
 for(const [s,gs] of P){
   const [p,Z,d,_,V,sq,cache]=s;let aa=Number(v_mod(AF,Z)),bb=Number(v_mod(BF,Z));
   if(!aa){if(!sq[bb])return p;continue;}
   let ok=false;
   for(let k=0;k<gs.length&&!ok;k++){
    const m=gs[k],r=Number(classes[k][0]%BigInt(m)),key=m*p+r;let v=cache.get(key);
    if(!v){let set=new Set;for(let j=r;j<d;j+=m)set.add(V[j]);v=Array.from(set);cache.set(key,v);}
    ok=v.some(z=>sq[(aa*z+bb)%p]);
   }
   if(!ok)return p;
 }
 return "open";
}


function jointrows(t,max){const [F,A,B,ph]=v_classes(t);return getJoint(ph).map(([r,m])=>[Number(r%2n),bs.filter(z=>z[0]<=max).map(([p,Z,d,D,V,sq])=>{const g=Number(v_gcd(m,D));const e=Number(r%BigInt(g));let f=Number(v_mod(F*A,Z)),b=Number(v_mod(F*B,Z));let mask=[];for(let i=e;i<d;i+=g)if(sq[(f*V[i]+b)%p])mask.push(i);return [p,d,mask];})]);}
function feasible(rows){const mods=rows.map(([,d],i)=>rows.reduce((l,[,e],j)=>{let g=i===j?1:gd(d,e);return l/gd(l,g)*g;},1));const A=rows.map(([,,x],i)=>[...new Set(x.map(e=>e%mods[i]))]);if(A.some(z=>!z.length))return false;const G=mods.map(m=>mods.map(d=>gd(m,d)));
function go(R){if(!R.length)return true;let k=R.reduce((a,b)=>b[1].length<a[1].length?b:a);return k[1].some(e=>{let P=R.filter(([i])=>i!==k[0]).map(([i,v])=>[i,v.filter(f=>(e-f)%G[i][k[0]]===0)]);return P.every(([,z])=>z.length)&&go(P);});}return go(A.map((x,i)=>[i,x]).filter(z=>mods[z[0]]>1));}
function find(t,max){const W=jointrows(t,max);return W.map(([par,r])=>{let lo=0,hi=r.length;if(feasible(r))return [par,0];while(hi-lo>1){const m=(lo+hi)>>1;if(feasible(r.slice(0,m)))lo=m;else hi=m;}let H=r.slice(0,hi),M=H.slice();for(const row of H){const s=M.filter(x=>x!==row);if(!feasible(s))M=s;}return [par,H.at(-1)[0],M.map(x=>x[0]),M.map(x=>x[1])];});}

for(const power of [1,2])console.log(JSON.stringify({power,...(function(){const ps=bs.filter(x=>x[0]<=83).map(x=>x[0]);const W=ts.map(t=>{const [F,A,B,ph]=v_classes(t);return getJoint(ph).map(([r,m])=>bs.filter(x=>x[0]<=83).map(([p,_,d])=>{const z=p**power;d*=p**(power-1);const D=BigInt(d),g=Number(v_gcd(m,D)),e=Number(r%BigInt(g));const a=Number(v_mod(F*A,BigInt(z))),b=Number(v_mod(F*B,BigInt(z)));let x=1,y=1,mask=[],sq=new Uint8Array(z);for(let i=0;i<z;i++)sq[i*i%z]=1;for(let i=0;i<d;i++){if(i%g===e&&sq[(a*y*y+b)%z])mask.push(i);[x,y]=[(5*x+12*y)%z,(2*x+5*y)%z];}return [p,d,mask];}));}); function fails(a,S){return W[a].every(rows=>!feasible(S.map(i=>rows[i])));}
let stats=[];for(let k=1;k<=7;k++){let sol=[],counts=[0,0,0],S=[];function walk(i){if(S.length===k){const j=fails(0,S);if(j)counts[0]++;if(j&&fails(1,S)){counts[1]++;if(fails(2,S)){counts[2]++;sol.push(S.map(i=>ps[i]));}}return;}for(let u=i;u<=ps.length-(k-S.length);u++){S.push(u);walk(u+1);S.pop();}}walk(0);stats.push([k,counts,sol.slice(0,20)]);if(sol.length)break;}return {ps,stats};})()}));
```
