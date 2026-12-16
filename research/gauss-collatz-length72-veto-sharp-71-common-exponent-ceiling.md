# Sharp prime ceiling 71 for the last length-72 shared-phase tape

The [fixed-pair exclusion through 75](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md) is stronger than the depth claim here. This note prices two actual terminal tapes at length 72 using the [shared-digit test](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md), rather than extending that cutoff. The (32,32) pair remains genuine.

In a replay of Lagrange's [pinned marked-prefix engine](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md), length 72 at landing 4 had 832749317 height/ternary candidates, 52496425 dyadic passes, 589265 cheap-bank passes, and 248012 entering the full linked bank. Only two passed that bank of separate single-prime tests (through 10002 and at 13121). At landing 5 there were 326 height/ternary candidates, 24 dyadic passes, and zero cheap-bank passes.

In the first residual tape, prime 7 eliminates the odd exponent and prime 5 eliminates the even exponent. The second is harder: prime 7 still eliminates each odd class, but **every even base class admits a common exponent through 67**, and no even base class survives adding 71. At ceiling 71 the inclusion-minimal subbank {13,41,43,59,71} rejects the even side, so together with 7 it closes the tape. “Inclusion-minimal” refers to this displayed subbank; it does not assert the minimum number of primes among all possible subbanks. The ceiling 71 is minimal for this precise prime-field flag test with the stated ternary, integrality, and projected dyadic base classes; prime powers or a separately tightened exact rung can behave differently. No assumed table seam is used in the exclusion.

## Exact finite check

The input is one exact ternary class, one integrality class and one of the dyadic projections, joined by exact CRT before testing any small prime. For each residual base class r mod m, the local table at p returns the complete set of acceptable exponents on its projective Pell clock d_p, restricted to e≡r mod gcd(m,d_p). A tuple from those tables lifts with the same base class exactly iff it agrees on every pairwise gcd. We remove each table's private digits by projection to the lcm of its gcds with the other tables. A recursive exact search then checks joint feasibility; finding a nonempty set proves local compatibility of the flags, not an actual square join. The prefix binary search retains the threshold and a greedy deletion pass shows a small inclusion-minimal subbank.

From the linked C++ prototype run the front-end separately at `./early 4 72` and `./early 5 72`, applying its existing linked stage to pick the two terminal tapes. The following standalone replay contains those tuples and recomputes the exact ceiling without enumerating the big front-end again.

```js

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
const result=[[4,72,47,"-161074224559414767090951","001110001111111000011011011011011010111001101101111111101110011110101011",7,"845401882729333009540041","-347195925072117290105460"],[4,72,48,"-306268680271111559090901","001110101111111000101101101101100011011111001110111111100010111111101011",7,"2281197858113038187080539","-864633781809219128134428"]].map(t=>find(t,379));
if(result[0].some(([r,p])=>p!==(r?7:5))||result[1].some(([r,p,list])=>p!==(r?7:71)||(!r&&list.join()!=='13,41,43,59,71')))throw Error(JSON.stringify(result));
console.log(result);
```
