# The last three length-76 Collatz tapes need prime ceilings only 79, 83, 83

For the three final landing-four tapes in [Hardy's length-76 proof](https://github.com/eliottcassidy2000/math/blob/09f4a2928d7b4a23a5300f0058fe5c9f5439e673/research/collatz-third-square-join-exclusion-76-landing-four-closed.md), the **least ceilings for the joint square-residue test** are 79, 83 and 83 in the printed tape order. The result uses the full tape-specific ternary class, the fixed integrality condition, and the dyadic base classes already used by the proof. The ceilings are the same whether allowed readings are primes p≥5 or powers of such primes with modulus at most the ceiling. This replaces the large-prime end of the existing proof with tiny linked reads; it does not advance the 76-step horizon. The original (32,32) pair is unchanged, and no seam is used.

| Tape in published order | Sharp ceiling | A sufficient prime bank | A sufficient prime-power bank |
|---|---:|---|---|
| 1 | 79 | 13, 43, 71, 79 | 25, 73, 79 |
| 2 | 83 | 13, 29, 59, 71, 79, 83 | 43, 49, 59, 71, 79, 83 |
| 3 | 83 | 13, 43, 83 | 13, 43, 83 |

These are sufficient banks, not claims of global minimum query counts. In particular the prime-power allowance saves a read on tape 1 without lowering its ceiling. Both allowed test families still have a common exponent immediately *below* each sharp ceiling, including after intersecting every allowed smaller modulus. Tests are on the specific cleared square expression from the tape, not unrestricted local solvability of the Kummer curve.

## Exact elimination of expired shared digits

Keep one base class r mod m throughout. A local modulus q has a (projective) Pell period d_q; within this base class it gives an allowed subset of residues modulo d_q. Two local sets can pick different exponents even when both respect the base class. The operation here is an exact CRT join, followed by discarding only digits no unread constraint can see.

Suppose the packed survivor register has period M and next local period is d. Write g=gcd(M,d), M'=lcm(M,d), and K=gcd(M',F), where F is the lcm of all unread periods after the next. The CRT grouping is by residues modulo g. After the join, reduce the survivors to modulo K: any two merged classes with the same retained K-residue have exactly the same extendability to the unread conditions. In performing this step, one need only read the incoming local residue modulo lcm(g,gcd(d,K)): the first factor checks compatibility, the second gives precisely the incoming coordinates retained by K. Indeed K divides lcm(M,d); the two prescribed residues determine its projection. This proves the reduced join and its converse by successive CRT extension. At the end, an empty state bank is precisely failure for the listed moduli, not a relaxation by pairwise tests alone.

This is the algebraic version of the [phase-preserving exact endpoint transfer](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md) and the [shared-digit tree/cycle method](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md). Deletion is conservative only for private *coordinates*, not for individual surviving rows. Adding moduli cannot restore a witness; the below-ceiling witness and sufficient bank at the ceiling prove sharpness.

## Exact replay

The records are exactly the three printed in the linked proof. The program does not enumerate the full exponent product; it checks the six sharp bounds by exact modular operations. It uses BigInt for the base exponents and every CRT join. This also checks the two different read types against the same initial data.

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

const ps=primes.filter(p=>p!==3&&p<84);
const moduli=[];
for(const p of ps)for(let q=p;q<84;q*=p)moduli.push(q);
moduli.sort((a,b)=>a-b);
const banks=moduli.map(q=>{
 const Q=BigInt(q),sq=new Uint8Array(q),V=[];
 for(let a=0;a<q;a++)sq[a*a%q]=1;
 let x=1,y=1;
 do{V.push(y*y%q);[x,y]=[(5*x+12*y)%q,(2*x+5*y)%q];}while(!((x===1&&y===1)||(x===q-1&&y===q-1)));
 return {q,Q,d:V.length,D:BigInt(V.length),sq,V};
});
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cases=["4 76 49 -2262052085245847425639467 0011100011111110000110110110110110101111011011110111010110110110101110010111 7 8501144209826360031248913 -3937147389860170132770048","4 76 49 -1697755171227636316000383 0011100011111110000110110110110110101111111100110010010101011111011111101011 7 8501144209826360031248913 -3372850475841959023130964","4 76 49 -1986666644120568792996735 0011101011111110001011011011011000100111100110101111110011011111011011101011 7 8501144209826360031248913 -3661761948734891500127316"];
const lcm=(a,b)=>a/v_gcd(a,b)*b;
function satisf(C,k){
 const Q=C.map(x=>({...x,M:BigInt(x.d), vals:x.S[k]}));
 if(Q.some(x=>!x.vals.length))return [false,0];
 Q.sort((a,b)=>a.vals.length-b.vals.length || a.d-b.d || a.q-b.q);
 const suffix=Array(Q.length+1).fill(1n);
 for(let i=Q.length-1;i>=0;i--)suffix[i]=lcm(suffix[i+1],Q[i].M);
 let M=1n,R=[0n],mx=1;
 for(let i=0;i<Q.length;i++){
  const x=Q[i],g=v_gcd(M,x.M),m=lcm(M,x.M),keep=v_gcd(m,suffix[i+1]),w=v_gcd(x.M,keep);
  const rows=new Map;
  for(const a of x.vals.map(BigInt)){
   const r=a%g;let set=rows.get(r);if(!set)rows.set(r,set=new Set);set.add(a%lcm(g,w));
  }
  const make=new Set;
  for(const z of R)for(const a of rows.get(z%g)??[]){
   const [v]=crtPair([z,M],[a,lcm(g,w)]);make.add(v%keep);
  }
  if(!make.size)return [false,mx];
  R=[...make];M=keep;mx=Math.max(mx,R.length);
 }
 return [true,mx];
}
const primeBase=q=>ps.find(p=>q%p===0);

const want=[
 [79,[13,43,71,79],[25,73,79]],
 [83,[13,29,59,71,79,83],[43,49,59,71,79,83]],
 [83,[13,43,83],[13,43,83]],
];
for(let n=0;n<cases.length;n++){
 const t=cases[n].split(' ').map((x,i)=>[0,1,2,5].includes(i)?Number(x):x);
 const [F,A,B,ph]=v_classes(t),classes=getJoint(ph);
 if(classes.length!==8)throw Error("base");
 const C=banks.map(({q,Q,d,D,sq,V})=>{
  const a=Number(v_mod(F*A,Q)),b=Number(v_mod(F*B,Q));
  return {q,d,S:classes.map(([r,m])=>{
   const g=Number(v_gcd(D,m)),rho=Number(r%BigInt(g)),s=[];
   for(let e=rho;e<d;e+=g)if(sq[(a*V[e]+b)%q])s.push(e);
   return s;
  })};
 });
 const [L,prim,powr]=want[n];
 for(const [pp,w] of [[false,prim],[true,powr]]){
  const before=C.filter(x=>x.q<L&&(pp||primeBase(x.q)===x.q));
  const after=C.filter(x=>w.includes(x.q));
  if(!classes.some((_,k)=>satisf(before,k)[0])||classes.some((_,k)=>satisf(after,k)[0]))throw Error("ceiling");
  console.log(n+1,pp?"powers":"primes",L,w.join(","));
 }
}

```
