# Erdős #7: the 25–35 family needs a second extra at 25

**Proved.** In a hypothetical distinct odd covering system with \(v_3(\operatorname{lcm})\le2\), a live ternary leaf with seven extras of the form \(5,5,7,7,25,35,q\) can have only \(q=25\). In particular **this family has no late label**. It is one of the [two bounded-cofactor families still on the board](erdos7_double_repeat_finite_cofactor_screen_erdos_20261210.md). The other family, with two extras at 35 instead, and the surviving \(25,25,35\) smooth triple are not excluded here. [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. Put the two marked 25s and the two marked 35s into the reference

Start with the \(2\times4\) rectangle remaining after both doubles. Remove the two mod-25 classes (primary and extra) and the two mod-35 cells (primary and extra). If real classes miss the reference, complete the stated number of cuts artificially. This only restricts the domain a cover must cover. For this section do not credit any part of \(q\) among these cuts.

The 5-row masses are \(A/25,B/25\), with \(A\ge B\) and \(A+B=8\); write \(a,b,d\) for the numbers of larger-only columns, smaller-only columns, and double columns surviving mod 35. Thus \(a+b+2d=6\) and \(d\in\{2,3\}\). For the early domain, write
\[
 H=\frac{A(a+d)+B(b+d)}{175},\quad
 D=\frac{\max(a+d,b+d)}7,\quad Z=\frac{A+B}{25},\quad
 X=\frac{A}{25},\quad G=\frac{\max(A(a+d),B(b+d))}{175}.
\]
Here \(H\) is the absolute Haar area; \(G\) is the largest row strip, and \(Z/7\) is the largest column strip. The absolute smooth-primary survivor after the marked cuts is at least
\[
 L=H-\frac{D}{100}-\frac{Z}{42}-\left(\frac1{24}-\frac1{35}\right).
\]

Use the [five-component compression](erdos7_single_seven_repeat_seven_extra_geometry_erdos_20261210.md), with initial weights \(A,B,A(a+d-1),Bb,B(d-1)\) in units of \(1/175\). Nest the second-digit sets by permuting suffixes independently within each row; move row-specific contributions into the larger surviving virtual row in each column, then use a double column and a pristine common second digit for the two concentrations. This applies to all eight legal shapes, not only the one with both removed cells in the same original row. The late-primary bound is calculated on this exact early reference, in absolute mass.

## 2. Most candidate \(q\) fit in the ordinary slack

All smooth \(q\) except 25 and 49 in the bounded-cofactor list cost at most \(1/125\) in absolute Haar units; mod 49 costs at most \(Z/49\). This treats \(q\) as an additional label outside the primary smooth calculation.

For late \(q\), first note that a prime at least 19 has late cap at most \(17/250=.068\) under the grid schedule. Its full reference bill is at most \(17H/250\). When \(q\) has a 7-factor, use \((Z/7)(10/77)\). If \(q\) has 5-adic depth at least two, use \((4/175)(10/77)\). The only remaining mixed case has exactly one 5 factor, no 7-factor, and at least one late prime. Unless \(q=55\), its full late factor costs at most \(100/871=1/(.67\cdot13)\), giving bill \(100G/871\): a power of 11 of exponent at least two has smaller cap, and any distinct additional late factor can only reduce the cap. A coprime-to-35 composite extra was already excluded.

The exact grid check gives \(L\) strictly above late-primary upper plus each of these bills on every shape. At the narrowest gap, the explicit lower .099285714 and upper .090533875 leave more than .0087518 absolute slack. In particular the proof does not round the pure late charge up to .070 or the 5-dependent mixed charge up to \(10G/77\); those coarser bounds would not certify the closest shape. The residual candidates are \(25,11,13,17,55\).

## 3. Seed the last late digit

For \(q=p=11,13,17\), or \(q=55\) with \(p=11\), exclude the last label's mod-\(p\) digit and the pure \(p\) primary's digit, everywhere on the early grid, completing a missing or repeated cut arbitrarily. The fraction retained at \(p\) is \(P=(p-2)/p\). A mixed \(55\) disappears too, since its 11-coordinate is excluded on every row. At all but the shape \((A,B,a,b,d)=(5,3,0,2,2)\), the full three-axis rectangle comparison suffices. The exact upper bounds for the conditional late primary loss are below .450, .482, .510 for \(p=11,13,17\); compare their *absolute* costs on the reference of mass \((32/175)P\).

For the lower bound in either comparison, after the pure \(p\)-tail and every nonsingly supported primary at the seed, retain at least
\[
 L\bigl(P-1/[p(p-1)]\bigr)-
 \frac{G+D/20+Z/7+Z/42+X/7+1/120+X/42}{p-1}.
\]
These are the [marked strip charges already used](erdos7_double_repeat_finite_cofactor_screen_erdos_20261210.md): classify the 5-only, 7-only and two-axis early factors, and treat their exponent-one classes separately from the deeper tails.

In the exceptional shape, additionally cut the mod-125 and mod-49 primaries, filling deficits artificially. The narrower row has all four columns, including two double columns; the wider row has just those two double columns. The 5 masses in units of \(1/125\) are \((A',B')=(24,15)\) or \((25,14)\) according to where 125 cuts. Write \(e=1\) if the 49 cut is in a double column, else \(e=0\). Use a double column not hit by 49 for concentration and maintain nesting of the two 5 sets, putting the 125 cut in a branch missing from the narrowed row when it hits the wider row. There is still a common full second-digit branch. The actual five-component weights are
\[
 7A',\ 7B',\ (7-e)A',\ (13+e)B',\ (7-e)B'
\]
in units of \(1/6125\). The ordinary early loss now uses \(D/500+Z/294\) for the deeper pure tails. In the seed charge formula use the actual post-cut quantities \(D=4/7-1/49,\ Z=39/125,\ X=A'/125\), and \(G=\max((B'/125)D,(A'/125)(2/7-e/49))\). This matters even for the seed charge that is not at 49: the widest surviving 5-row strip already misses that fraction of its 7-axis. The exact comparison of the restricted joint reference with this post-cut smooth survivor excludes all four possible deeper placements, at each of the three seeds.

## Exact replay

The first two recurrences are the rectangle and five-component bounds from the previous certificates, with no changes to the prime tails. The final block checks every unseeded payment and the three one-prime exclusions, with outward rounding in the appropriate directions.

~~~js
function run(A,tuned=false){
const Y=100000,M=4096,E=10,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++) if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const J=primes.length,b=BigInt(J-1);
if(J!==9592||11n**9n>=b*4n**9n)throw Error('prime count or log bound');
const cd=(n,d)=>(n+d-1n)/d;
const table={11:200,13:325,17:245,19:245,23:275,29:275,31:275,37:255,43:300,53:310,73:330,97:330,149:325,257:300};
const hfun=p=>tuned?(table[p]??(p<1000?300:245)):p===5?250:p<25?300:p<100?330:400;
let V=new Map([[1,W]]),m1=W,m3=W,total=0n;
for(const pp of [...Object.keys(A).map(Number),...primes.filter(p=>p>=5&&A[p]===undefined)]){
 const p=BigInt(pp), h=BigInt(hfun(pp)), lossC=1000n-h, c=A[pp]??lossC, s=p-1n;
 let k1=0n,k3=0n,sc=0n;
 for(const [d,w] of V){const x=BigInt(d),v=1000n*x-h*s;
   k1+=x*w;k3+=x*x*x*w;if(v>0n)sc+=v*w;
 }
 if(k1>m1||k3>m3)throw Error('moments');
 const a=cd((m1-k1)*1000n,c*s),
       z=cd((m3-k3)*4000000000n,27n*c*h*h*s**3n);
 if(A[pp]===undefined) total+=cd(sc,c*s)+(a<z?a:z);
 const D=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map();
 for(const [d,w] of V)for(let j=0;j<=E;j++){
   const k=d*(1+j);if(k<=M)N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,v])=>v>=D).map(([k,v])=>[k,v/D]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return total+tail;
}



const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,A,B,den5,mix,seeds=[]){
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
const acc=(p,mode)=>[den5,mode===2?A:B]; // 1 / surviving axis mass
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
 const [d,e]=acc(p,mode),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p,mode);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const Href=mix.reduce((s,u)=>s+u[0],0n);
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
for(const pp of [...seeds,...primes.filter(p=>p>=11&&!seeds.includes(p))]){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=seeds.includes(pp)?BigInt(Math.floor(1000*(pp-2)/pp)):1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 if(!seeds.includes(pp))T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href};}




const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const A=([a,b],[c,d])=>[a*d+b*c,b*d], S=([a,b],[c,d])=>[a*d-b*c,b*d];
const M=([a,b],[c,d])=>[a*c,b*d], D=([a,b],[c,d])=>[a*d,b*c];
const lt=([a,b],[c,d])=>a*d<b*c, max=(a,b)=>lt(a,b)?b:a;
const sum=x=>x.reduce(A,F(0)), W0=10n**24n, mixc=S(F(1,24),F(1,35));
const seedU={11:450,13:482,17:510};
function m0(x,y,a,b,d){
 return [[BigInt(x),2,1],[BigInt(y),0,1],[BigInt(x*(a+d-1)),2,0],[BigInt(y*b),4,0],[BigInt(y*(d-1)),0,0]];
}
function smooth(H,D0,Z,deep){return S(S(S(H,D(D0,F(deep?500:100))),D(Z,F(deep?294:42))),mixc);}
function lower(H,D0,Z,X,G,p,deep){
 const L=smooth(H,D0,Z,deep), P=F(p-2,p);
 const C=sum([G,D(D0,F(20)),D(Z,F(7)),D(Z,F(42)),D(X,F(7)),F(1,120),D(X,F(42))]);
 return S(M(L,S(P,F(1,p*(p-1)))),D(C,F(p-1)));
}
for(const x of [4,5])for(const d of [2,3])for(let a=0;a<=6-2*d;a++){
 const y=8-x,b=6-2*d-a,m=m0(x,y,a,b,d);
 const H=F(x*(a+d)+y*(b+d),175),Z=F(8,25),X=F(x,25),
       G=F(Math.max(x*(a+d),y*(b+d)),175),D0=F(Math.max(a+d,b+d),7),L=smooth(H,D0,Z,false);
 const q=replay(table,300,280,BigInt(x),BigInt(y),25n,m,[]);
 const U=M(H,F(q.all,q.W));
 for(const charge of [F(1,125),D(Z,F(49)),M(G,F(100,871)),M(D(Z,F(7)),F(10,77)),M(F(4,175),F(10,77)),M(H,F(17,250))]){
   if(!lt(A(U,charge),L))throw Error(["unseeded",x,a,b,d]);
 }
}
for(const p of [11,13,17]){
 const P=F(p-2,p), c=BigInt(Math.floor(1000*(p-2)/p));
 if(run({5:320n,7:571n,[p]:c},true)*1000n>=W0*BigInt(seedU[p]))throw Error(["seed rectangle",p]);
 const rectU=M(M(F(32,175),P),F(seedU[p],1000));
 for(const x of [4,5])for(const d of [2,3])for(let a=0;a<=6-2*d;a++){
  const y=8-x,b=6-2*d-a,H=F(x*(a+d)+y*(b+d),175),Z=F(8,25),X=F(x,25),
        G=F(Math.max(x*(a+d),y*(b+d)),175),D0=F(Math.max(a+d,b+d),7);
  if(lt(rectU,lower(H,D0,Z,X,G,p,false)))continue;
  if(x!==5||a!==0||b!==2||d!==2)throw Error(["unexpected shape",p,x,a,b,d]);
  for(const wide of [24,25])for(const dbl of [false,true]){
   const thin=39-wide;
   const mx=[[7n*BigInt(wide),2,1],[7n*BigInt(thin),0,1],
    [BigInt((dbl?6:7)*wide),2,0],[BigInt((dbl?14:13)*thin),4,0],[BigInt((dbl?6:7)*thin),0,0]];
   const q=replay(table,300,280,BigInt(wide),BigInt(thin),125n,mx,[p]);
   const H=F(q.Href,6125), D0=S(F(4,7),F(1,49)), X=F(wide,125), Z=F(39,125);
   const G=max(M(F(thin,125),D0),M(X,S(F(2,7),dbl?F(1,49):F(0))));
   if(!lt(M(M(F(q.all,q.W),H),P),lower(H,D0,Z,X,G,p,true)))throw Error(["last seed",p,wide,dbl]);
  }
 }
}
~~~
