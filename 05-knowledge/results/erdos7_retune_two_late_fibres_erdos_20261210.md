# Erdős #7: retuning a marked prime removes six more last-slot values

**Proved.** In the [seven-extra double-35 chart](erdos7_last_mixed_slot_hinge_erdos_20261210.md) of a hypothetical distinct odd cover with \(v_3(\mathrm{lcm})\le2\), the remaining slot \(q\) cannot be \(19,95,133,665,119,\) or \(595\). The four labels with late prime 19 are all excluded. At late prime 17, the tags sharing a factor 7 are excluded, while \(17,85\) remain. This reduces the nonsmooth bank from 17 to 11:
\[
\{11,13,17,55,65,77,85,91,275,385,455\}.
\]
The smooth bank and the other \(25,25,35\) chart are unchanged. This is a local exclusion, not a proof of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## 1. A convex one-coordinate tuning rule

In the exact (unrounded) comparison, hold the order and all distortion cutoffs but \(\delta_p\) fixed. Put \(\lambda=(1-\delta_p)^{-1}\), with \(1\le\lambda\le p\). The full scalar loss envelope is convex and piecewise affine in \(\lambda\).

At the stage being varied, the envelope at an incoming state is \(\max(0,1-(1-\alpha)\lambda)\). Here \(\alpha\) is fixed once the incoming state is fixed; for the marked single-extra test it is \(D/(p-1)+I/p\). This is a convex hinge in \(\lambda\). At every later stage the independent comparison coordinate \(E_p\) has mass \(1-\lambda/p\) at 0 and mass \(\lambda(p-1)p^{-(e+1)}\) at \(e\ge1\). Thus integrating any fixed subsequent comparison function produces an affine function of \(\lambda\). This argument also applies to the sum of all subsequent losses: on the compact tested interval it is finite by the third-moment tail bound, or one can take its finite affine partial sums and their endpoint limits. Earlier terms are constant.

Consequently an exact one-coordinate optimum on a compact interval occurs at an endpoint or an incoming breakpoint. For \(D\in\mathbb N\) and \(I\in\{0,1\}\), the only interior cutoffs to consider are \(D/(p-1)+I/p<1\). This explains why retuning near the next active divisor-count boundary is useful. The rounded finite recurrence itself need not be convex, and the proof uses explicit admissible cutoffs, not a claim of numerical optimality.

## 2. Two retunings, four geometries, no split at a late seed

The [marked hinge proof](erdos7_last_mixed_slot_hinge_erdos_20261210.md) already handles the incomplete mod-35 rectangle for **all** last late labels, so leave that part unchanged. Use its same five-cell reference and three enlarged ghost references for the remaining cases.

* At \(p=19\) use \(\delta_{19}=.290\). Ignore the early tag entirely: the pure \(q=19\) envelope dominates every \(5^a7^b19\) envelope pointwise. One test therefore removes all four remaining values with late prime 19.
* At \(p=17\) use \(\delta_{17}=.310\) and retain the tags \((a,b)=(0,1),(1,1)\). This tests \(119,595\). Only the tagged incoming subprobability pays the increment.

Both schedules use \(\delta_{11}=.300\). The geometry and its smooth lower floors are identical to the preceding proof. The survivor has absolute mass at least \(1/10,\,19/196,\,337/3500,\,13/140\) in the four respective branches. No class below the bound is assumed to be feasible.

## 3. Pay the remote tail on its own schedule

The finite state recurrence through \(10^5\) is unchanged, but use its third-moment upper endpoint instead of charging the old aggregate tail. On \(10^5<p\le10^6\), use \(\delta_p=.45\) and propagate just the upward-rounded third moment. If \(M_3\) is its current bound, this charges
\[
\frac{4M_3}{27(1-\delta_p)\delta_p^2(p-1)^3}
\]
at stage \(p\). This upper bound holds for the full distribution whether or not a previous state table retained the contributing state, so there is no second truncation or propagation of omitted states here. Beyond \(10^6\) use \(\delta_p=.5\) and [Dai–Li–Li–Yi, Lemma 2.10](https://arxiv.org/html/2611.15110v1#S2.SS3) with \(\ell=11\), \(\beta=14.1\), and stage coefficient \(32/27\). The growth inequality follows from \(2(7p^2-2p+1)\le14.1(p-1)^2\) for these primes. There are 78,498 primes through \(10^6\), and \((11/4)^{11}<78497\) proves the needed logarithmic lower bound. The sum from the final moment is thus bounded by \( (32/27)M_3/[78497^2\cdot 121\cdot 10.9]\). The outward rounding and exact strict comparisons are below.

## Exact replay

Run in Node.js. The closures are integer comparisons. The printed final column is only a decimal display of each verified positive gap.

~~~js
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,ax,hasB,custom=null){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p)=>p===5n?[125n,ax]:[49n,6n]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const mix=custom??(hasB?[[21n*ax,2,0],[150n,1,2],[ax,2,3],[150n,0,2]]:[[21n*ax,2,0],[175n,1,1],[175n,0,1]]); const Href=mix.reduce((s,u)=>s+u[0],0n);
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],Href*Q[1]);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(Href*d);
 if(!s)continue;
 const k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}

const flags=[[0,0],[1,0],[0,1],[2,0],[1,1]];
const ceilMass=(mode,p,k)=>{
 if(k===0)return [1n,1n];
 if(mode===0)return [0n,1n];
 if(k===1)return [1n,1n];
 if(mode===3)return [0n,1n];
 if(mode===1)return [1n,p**BigInt(k-1)];
 const [a,b]=acc(p);return [a,b*p**BigInt(k)];
};
const slabs=flags.map(([a,b])=>{
 let V=new Map(), mass=[0n,1n];
 for(const [c,x,y] of mix){
  mass=add(mass,sc(mul(ceilMass(x,5n,a),ceilMass(y,7n,b)),c));
  for(let i=a;i<=E;i++)for(let j=b;j<=E;j++){
   const [n,d]=mul(prob(x,5n,i),prob(y,7n,j));
   const w=W*c*n/(Href*d);if(!w)continue;
   const k=(1+i)*(1+j);V.set(k,(V.get(k)??0n)+w);
  }
 }
 return {V,mass:cd(W*mass[0],Href*mass[1])};
});
const extras=[];
for(const pp of primes.filter(p=>p>=11)){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(pp<=79){
 extras.push([pp,slabs.map(({V,mass})=>{
  let num=0n,ret=0n;
  for(const [d,w] of V){
   const v=(1000n*BigInt(d)-h*s)*p,after=v+1000n*s;
   num+=w*((after>0n?after:0n)-(v>0n?v:0n));ret+=w;
  }
  if(ret>mass)throw Error("slab mass");
  return cd(num+(mass-ret)*1000n*s,p*c*s);
 })]);
 }
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 if(pp<79)for(const slab of slabs){
  const R=new Map();
  for(const [d,w] of slab.V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
   const k=d*(j+1);R.set(k,(R.get(k)??0n)+w*weights[j]);
  }
  slab.V=new Map([...R].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 }
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href,extras,m3};}




const Y=1000000,sieve=new Uint8Array(Y+1),ps=[];
for(let p=2;p<=Y;p++)if(!sieve[p]){ps.push(p);if(p*p<=Y)for(let q=p*p;q<=Y;q+=p)sieve[q]=1;}
const b=BigInt(ps.length-1);if(ps.length!==78498||11n**11n>=b*4n**11n)throw Error("sieve");
const cd=(n,d)=>(n+d-1n)/d;
function extend(m){
 let T=0n;
 for(const pp of ps)if(pp>100000){
  const p=BigInt(pp),s=p-1n;
  T+=cd(4000000000n*m,27n*550n*450n**2n*s**3n);
  m=cd(m*(550n*s**3n+1000n*(7n*p*p-2n*p+1n)),550n*s**3n);
 }
 return T+cd(32n*m*10n,27n*b*b*121n*109n);
}

const cases=[
 [20n,false,[[1n,1,1],[3n,1,0],[1n,0,1]],35n,1n,10n],
 [20n,false,null,6125n,19n,196n],
 [20n,true,null,6125n,337n,3500n],
 [19n,true,null,6125n,13n,140n]
];
const recipes=[[19,290,[0]],[17,310,[2,4]]];
for(const [p,h,indices] of recipes)for (const [x,cut,m,D,N,L] of cases) {
 const q=replay({...table,11:300,[p]:h},300,280,x,cut,m);
 const t=q.T+extend(q.m3),u=q.extras.find(r=>r[0]===p)[1];
 for (const i of indices) {
  const g=N*D*q.W-q.Href*(t+u[i])*L;
  if(g<=0n)throw Error([p,String(x),cut,i,String(g)]);
  console.log(p,String(x),cut,i,String(t+u[i]),Number(g)/Number(D*L*q.W));
 }
}
~~~
