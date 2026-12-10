# Erdős #7: charge the last late label inside its prime's distortion stage

**Proved.** In a hypothetical distinct odd covering system with \(v_3(\mathrm{lcm})\le2\), suppose a live ternary leaf has the seven-extra list \(5,5,7,7,35,35,q\). Then a smooth \(q\) belongs to \(\{49,125,175,245\}\). Otherwise
\[
q\in\{11,13,17,19,\ 55,65,77,85,91,95,119,133,\ 275,385,455,595,665\}.
\]
Thus the last late factor can only be a single prime from \(11,13,17,19\), and the largest remaining cofactor is \(665\). This refines the [bounded-cofactor screen](erdos7_double_repeat_finite_cofactor_screen_erdos_20261210.md) for the second family only. The [other family](erdos7_25_35_family_requires_second_25_erdos_20261210.md) still has the smooth triple \(25,25,35\). [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. Retain the early tag, and add the extra before clipping

Use one primary per cofactor. For \(q=5^a7^bp\), the last extra contributes on the \(p\)-fibre at most \(1/p\) times its early tag. Include this extra in the covered fibre set at stage \(p\), instead of paying its distorted class mass separately. The class-cap bound \(1/((1-\delta_p)p^e)\) for a fixed \(p^e\)-class follows from the distortion density bound and does not depend on how many classes are included in the fibre union. Thus comparison laws for all subsequent primes stay unchanged.

Apply the [conditional convex comparison](https://arxiv.org/html/2611.15110v1#S2.SS2) to the combined sum. In the five-cell and ghost comparisons every early tag moves by exactly the same rules as a primary tag with those 5- and 7-exponents. This includes the virtual-row move in a single column, which only adds possible matches. In the balanced virtual shape the neither-positive component may still be increased to 5-positive because the entire shifted hinge is increasing. After compression put
\[
 D=(1+E_5)(1+E_7)\prod_{11\le r<p}(1+E_r),\quad
 I=\mathbf 1_{\{E_5\ge a,E_7\ge b\}},\quad
 \Phi_p(t)=\frac{(t-\delta_p)_+}{1-\delta_p}.
\]
The envelope for all primaries is \(D/(p-1)\); the new envelope for the combined sum is \(D/(p-1)+I/p\). The stage upper bound therefore increases by exactly the expectation of the difference of these two envelope hinges. This is **not** obtained by subtracting two upper estimates for the true loss. The saved mass is the gap between a global class bill and the increment of the same convex comparison envelope. In particular a state with \(D/(p-1)+1/p\le\delta_p\) pays nothing, even if its early tag is present.

To compute the increment for one tag, start an additional state table with the same initial digit distribution restricted to \(I=1\), without renormalization, and propagate it only as far as the last tested prime. The retained mass rows round downward. On missing marked mass use the universal increment cap \(1/[p(1-\delta_p)]\). This is rigorous for arbitrary \(p\)-adic depths because the primary first/third moment bounds and prime tail are unchanged, and the marked correction charges every dropped state at its maximal possible rate.

## 2. Geometry and the cutoffs

* When fewer than three mod-35 classes hit, the [smooth lower bound](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md) is \(6/35-4/140-2/210-(1/24-1/35)\), against the rectangle upper \(.434(8/35)\). For \(p\ge17\), a full absolute last-label charge \((8/35)/(.67p)\) fits. At \(p=11,13\), drop the early tag but note that the augmented hinge still vanishes at \(D=1\) under the rectangle schedule \(\delta_{11}=.2,\delta_{13}=.325\). For the rectangle comparison the probability of \(D=1\) is at least \(z=(1/2)(1-1000/(571\cdot7))\) at 11 and \(z(39/44)\) at 13. These follow from the independent zero-depth probabilities at seeded 5, seeded 7 and, at 13, the prior distorted stage 11. Pay the entire last-label cap only on the complement of \(D=1\); this also fits. Hence the replay below need only test five surviving cells.
* A balanced real \(3+2\) chart has smooth floor \(1/10\), and a \(4+1\) chart with the primary mod-25 in the short row or missing has an even larger floor. The virtual \(4+1\) law bounds all of these cases. The remaining three ghost references are exactly those in the [coprime-composite proof](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md), with smooth floors \(13/140+1/245,\ 13/140+3/875,\ 13/140\) respectively. Use the established \(\delta_{11}=.30\) retuning only on the last reference.
* If the full part of \(q\) coprime to 35 is composite, the same coprime-composite argument works unchanged: at each fixed early address the late class is either empty or a single class of that composite modulus, so it costs at most \(3/200\) of the **smooth survivor**. Use the unretuned schedules of that proof for this case. For a single \(p\ge83\) the relative bill likewise fits, now with \(7/400\): at \(83\) the schedules have \(1-\delta_{83}\ge .70\), and \(p\ge89\) uses \(1-\delta_p\ge.67\). The rectangle check above applies as well, and the three ghost replays and five-cell replay have strict headroom for this relative bill.
* For \(p\ge11\) the uniform absolute budget \(1/625\) from the [bounded-cofactor screen](erdos7_double_repeat_finite_cofactor_screen_erdos_20261210.md) applies when \((a,b)\) dominates \((3,0),(0,2)\) or \((2,1)\) componentwise. Indeed a \(5^a\)-factor restricts to absolute width \(5^{-a}\) if \(a>0\), and otherwise the full width is at most \(2/5\); use \(7^{-b}\) or \(4/7\) at the other axis and multiply by \(100/(67p)\). The enlarged references still lie in the original two-by-four first-digit grid. The same budget eliminates the smooth \(343\), since its absolute mass is at most \((2/5)/343\). The earlier \(25,35,q\) theorem already excludes the smooth triple \(25,35,35\), because the extra list is unordered.
* The remaining tag pairs are \((0,0),(1,0),(0,1),(2,0),(1,1)\). The exact replay tests all such tags for \(11\le p\le79\), taking the union of the failures across the four cases. For every tested \(p\ge23\) the smallest absolute strict gap in this calculation exceeds \(29/10^6\). No surviving entry is claimed to be feasible.

## Exact replay

Run in Node.js. The five marked tables represent non-normalized subprobabilities on the same compressed law; the remainder bound uses their exact masses rounded up. The terminal assertions use only integer arithmetic and also check the sharp baseline loss numerators before applying the tag increment.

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
return {W, T,tail,all:T+tail,Href,extras};}




const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], lt=([a,b],[c,d])=>a*d<b*c;
const B=F(13,140), J=F(8,35), R=mul(F(434,1000),J);
const fewer=sub(sub(sub(F(6,35),F(4,140)),F(2,210)),sub(F(1,24),F(1,35)));
const z0=mul(F(1,2), sub(F(1),F(1000,571*7)));
for(const [cap,nonzero] of [[F(1000,800*11),sub(F(1),z0)],
                           [F(1000,675*13),sub(F(1),mul(z0,F(39,44)))],
                           [F(100,67*17),F(1)]]){
 if(!lt(add(R,mul(J,mul(cap,nonzero))),fewer))throw Error("rectangle");
}
for(const cap of [F(2,5*343),F(400,67*11*5**3*7),F(200,67*11*5*7**2),
                  F(100,67*11*25*7)]){
 // First cap: smooth 343. Others: minimal exponents outside the tracked bank.
 // For the pure-5 first cap with exponent 3, keep all four 7-columns.
 if(!lt(cap,F(1,625)))throw Error("early power");
}
if(!lt(F(1000,700*83),F(7,400))||!lt(F(100,67*89),F(7,400)))
 throw Error("large prime comparison");
const branches=[
 [20n,false,[[1n,1,1],[3n,1,0],[1n,0,1]],35,F(1,10),false,672055556237754874220623n],
 [20n,false,null,6125,add(B,F(1,245)),false,744255605744842824676041n],
 [20n,true,null,6125,add(B,F(3,875)),false,761343653863901008038089n],
 [19n,true,null,6125,B,true,778144477787766747977755n]
];
const unresolved=new Set();
let min23=null;
for(const [x,cut,custom,den,L,tuned,check] of branches){
 const q=replay(tuned?{...table,11:300}:table,300,280,x,cut,custom);
 if(q.all!==check)throw Error("base budget");
 if(!lt(F(q.Href*q.all,BigInt(den)*q.W),mul(F(393,400),L)))throw Error("relative budget");
 for(const [p,cost] of q.extras)for(let i=0;i<5;i++){
  const U=F(q.Href*(q.all+cost[i]),BigInt(den)*q.W);
  if(!lt(U,L))unresolved.add(p*[1,5,7,25,35][i]);
  if(p>=23){
   const g=sub(L,U);
   if(min23===null||lt(g,min23))min23=g;
  }
 }
}
const expect="11,13,17,19,55,65,77,85,91,95,119,133,275,385,455,595,665";
const list=[...unresolved].sort((a,b)=>a-b).join(",");
if(list!==expect||!lt(F(29,1000000),min23))throw Error(["residual",list]);
console.log(list);
~~~
