# Erdős #7: the last seven-extra type reduces to two bounded-cofactor families

**Proved.** In a distinct odd cover of ternary depth at most two, let a live leaf have exactly seven extra labels. Its extra list is
\[
 (5,5,7,7,25,35,q)\quad\text{or}\quad(5,5,7,7,35,35,q).
\]
If \(q\) is smooth its only possibilities are \(25,49,125,175,245,343\). Otherwise \(q<5600\), its full part coprime to 35 is below 280, and a composite coprime to 35 is impossible. In particular two late extras are impossible. This narrows the [last double-repeat type](erdos7_single_seven_repeat_closed_erdos_20261210.md); it is not an exclusion of these remaining lists or a solution of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## 1. Last three slots, after the two doubles

Use the tuned \(2\times4\) reference, with primary late loss below .434. The same bank check as in the [repeat-at-seven screen](erdos7_seven_extra_no_seven_repeat_screen_erdos_20261210.md), after the [coprime-composite exclusion](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md), gives the possible triples (pure late, smooth, mixed late)
\[
 (0,1,2),(0,2,1),(0,3,0),(1,1,1),(1,2,0),(2,1,0).
\]

With two late slots the smooth extra is 25 or 35; the stronger of the other smooth charges is at most \(1/140\) in absolute early units, insufficient even with two maximal pure-prime costs. The corresponding conditional smooth floors are \(269/480\) and \(17/32\). A mixed late label must be \(5p\): a 7-label, deeper early exponent, or any additional late factor costs at most \(.114/4\); even with the best other label this cannot suffice. For each pure prime the conditional first-digit price is \(w(p)=1/[p(1-\delta_p)]\), and for \(5p\) the bound is \(w(p)/2\). Use the conditional product for pure labels, a factor \(1-2w(p)\) for two at the same prime, and an unconditional union bound for mixed labels. Weight \(w(23)\) dominates every prime at least 23; no allowable pair uses even this sentinel. The required exact seed multisets, remembering a mixed \(5p\) only by its late prime, are:
* smooth 25: \((11,11),(13,13)\);
* smooth 35: \((11,11),(13,13),(11,13),(11,17),(13,17)\).

With just one late slot, the smooth extras must both be from \(25,35\); if one is not, even the cheapest smooth survivor using 35 and a charge \(1/140\) exceeds the maximum late allowance. For the pair \(25,25\), the floor is \(223/480\) and the lone late cofactor can only be one of \(11,13,17,19,55,65,85,95\). With all three slots smooth, at least one is 35: if no 35 and at most one 25, the two other charges individually cost at most \(1/140\); with two 25s the effective charge for any third smooth label other than 35 is at most \(1/175\) (subtract the two 25s on their own axis first). Either bound leaves more than .434. If only one 35 occurs, at least one 25 must occur too, by the two remaining \(1/140\) bounds. Thus, once the seeded closures below are proved, both surviving families in the statement are exhaustive.

## 2. Seed closures

For each marked late prime remove its primary first digit and the first digit of each extra using that prime, on the whole reference, even if the original extra is mixed. Add artificial cuts to complete the stated number if necessary. Also remove all classes at 25 and all cells at 35, again filling deficits if needed. This leaves exactly the local geometry treated in the [single-seven-repeat grid proof](erdos7_single_seven_repeat_seven_extra_geometry_erdos_20261210.md), with four rather than five columns. Use masses \(A/25,B/25\) with \(A\ge B\), and \(a,b,d\) denoting respectively the larger-only, smaller-only and double columns.

Write \(H\) for this early mass, \(D\) for the maximum retained row count divided by seven, \(Z\) for the largest unscaled column sum, \(X=A/25\), and \(G\) for the largest actual surviving row strip. Let
\[
 L=H-D/100-Z/42-(1/24-1/35),\qquad
 C=G+D/20+Z/7+Z/42+X/7+1/120+X/42.
\]
The early smooth survivor is at least \(L\), and \(C/(p-1)\) bills all mixed cofactors using \(p\) as their sole late prime. If there are two distinct seeds \(p,q\), multiply \(L\) by both of their pure-survivor lower fractions; the single-seed mixed charges get multiplied by the *untrimmed* retained fraction for the other seed. The cofactors involving both seeds cost at most \((H+C)/[(p-1)(q-1)]\), including those using only those two primes. All of these use ordinary union bounds on the marked domain. The formulas with one seed just have one lower fraction and one mixed charge.

Use three comparisons, retaining the existing moment and prime-tail rounding:
1. The full product rectangle after pure cuts handles both smooth-25 repeated-seed cases, both smooth-35 repeated-seed cases, and all single-seed \(25,25\) shapes except \((A,B,a,b,d)=(5,2,0,1,3)\) at 11 or 13.
2. The exact five-component virtual grid from the single-repeat proof handles those two exceptions. With smooth 35 and distinct seeds it also handles all cases except \((p,q)=(11,13)\), shape \((5,4,0,2,2)\).
3. In that last shape also cut the pure 125 and 49 digits, completing artificial cuts if needed. The wider row has two cells, both double; the narrower row has four. The new row masses \(A'/125,B'/125\) are \((24,20)\) or \((25,19)\). Put the target for 7-compression in a double column unaffected at 49, align the second 5-digits to nest the narrower suffix set in the wider one, and choose a common pristine branch. As in the prior proof, a cut at 125 in the wider row can be placed in the second-digit branch missing from the narrower. Let \(e\) be 1 if the 49 cut hits a double column and 0 otherwise. In units \(1/6125\) the five component weights are
\[
 7A',\ 7B',\ (7-e)A',\ (13+e)B',\ (7-e)B'.
\]
The remaining deeper losses are \(D/500+Z/294\) rather than \(D/100+Z/42\), and now \(D=4/7-1/49,\ Z=44/125,\ X=A'/125\) and \(G=\max\{(A'/125)(2/7-e/49),(B'/125)D\}\). Thus the *regular* mixed-seed charge benefits from the cut at 49 too. The four exact upper losses are below .045312, .045231, .045997, .045891, respectively (order: wider 125, 49 single/double, then narrower 125, single/double). Their smooth floors exceed .050923, .048294, .049994, .047255. This excludes the last two-seed branch.

## 3. A uniform perturbation budget for the final slot

For either final family, compare the two smooth slots \(25,35\) or \(35,35\) with the [two residual coprime-composite charts already excluded](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md). The last cofactor \(q\) is excluded from late distortion (if nonsmooth) and paid separately. The same geometry excludes **any** last label of absolute mass at most \(1/625\) under each reference used. Indeed the initial rectangle, five-cell and first two deep-shape margins in that proof survive subtracting \(1/625\) from the smooth floor. At the final forced deep shape, change only \(\delta_{11}\) from .29 to .30; the same ghost replay then gives exact absolute upper \(718\cdot778144477787766747977755/(6125\cdot10^{24})<.091218\), strictly below \(13/140-1/625\). For example the two easier deep floors after payment are \((13/140+1/245)-1/625>.0953\) and \((13/140+3/875)-1/625>.0946\), above .093564 and .091983.

For smooth \(q\) its cost is at most \(1/q\). For other \(q\), write \(q=5^a7^b q_*\). In absolute early Haar mass the label occupies at most \(1/(5^a7^b)\); conditional on any early address it hits the remaining coordinates with probability at most \(q_*^{-3/4}\). The latter bound follows by multiplying the conditional class caps in prime order: every late inverse survival factor is at most \(p^{1/4}\) in all the schedules used here. Thus if \(q\ge5600\), an absolute upper bill \(q^{-3/4}<1/625\) applies. Also if \(q_*\ge280\), the conditional late bill is below \(3/200\), so the original *multiplicative* payment argument from the coprime-composite exclusion applies without any need to bound the early part. Both directions constrain the same remaining lists. This is not a claim that every listed cofactor has a viable placement.

## Exact finite checks

The code verifies the bank and all seeded cases. The two recurrences are those of the prior rectangle/grid proofs; both seed primes precede the distorted primes. For the last paragraph's retuned number, the earlier ghost replay uses the same parameters with the sole change \(\delta_{11}=.30\).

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



const f=(n,d=1)=>[BigInt(n),BigInt(d)], one=f(1), zero=f(0);
const add=([a,b],[c,d])=>[a*d+c*b,b*d], sub=([a,b],[c,d])=>[a*d-c*b,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-c*b, pos=x=>cmp(x,zero)<0n?zero:x;
const lt=(a,b)=>cmp(a,b)<0n, min=(a,b)=>lt(a,b)?a:b;
const fold=A=>A.reduce(add,zero), prefix=(A,k)=>fold(A.slice(0,k));
const dup=A=>A.sort((a,b)=>lt(a,b)?1:lt(b,a)?-1:0).flatMap(x=>[x,x]);
const primes=[11,13,17,19,23,29,31,37,41,43,47,53];
const tab={11:200,13:325,17:245,19:245,23:275,29:275,31:275,37:255,43:300,53:310,73:330,97:330,149:325,257:300};const th=p=>tab[p]??(p<1000?300:p<=100000?245:500);const W=p=>f(1000,p*(1000-th(p)));
const P=(k)=>primes.reduce((z,p,j)=>mul(z,sub(one,mul(f(Math.max(0,Math.min(2,k-2*j))),W(p)))),one);
const N=4000;
const factors=q=>{
 let x=q,F=[];
 for(let p=5;p*p<=x;p+=2)if(!(x%p)){F.push(p);while(!(x%p))x/=p;}
 if(x>1)F.push(x);return F;
};
const mixed=[];
for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)mixed.push(f(1n,5n**BigInt(i)*7n**BigInt(j)));
const M=dup(mixed);
if(!lt(f(1n,5n**9n*7n),M[19]))throw Error("mixed tail");
function screen(a,b,k,m11=2,m13=2,m17=2,m19=2,m23=2){
 const X=f(4-a,5),Y=f(6-b,7),R=mul(X,Y);
 const later=[];
 for(let q=11;q<=N;q+=2)if(q%3){
  const F=factors(q);
  if(F.at(-1)<11||F[0]===q||!(q%5===0||q%7===0))continue;
  let v=f(1,q);
  for(const p of F)v=mul(v,p===5?div(one,X):p===7?div(one,Y):f(1000,1000-th(p)));
  later.push(v);
 }
 const C=dup(later);
 const [g,h]=mul(R,C[19]);
 if(g**4n*BigInt(N)**3n<=h**4n)throw Error("composite tail");
 const axis=(p,s)=>fold(Array.from({length:s},(_,j)=>f(1n,BigInt(p)**BigInt(2+(j>>1)))));
 const A=Array.from({length:k+1},(_,s)=>pos(sub(sub(X,f(1,20)),axis(5,s))));
 const B=Array.from({length:k+1},(_,s)=>pos(sub(sub(Y,f(1,42)),axis(7,s))));
 const S=Array.from({length:k+1},(_,s)=>{
  let r=one;
  for(let i=0;i<=s;i++)for(let j=0;j<=s-i;j++){
   const l=div(pos(sub(sub(mul(A[i],B[j]),f(1,24)),prefix(M,s-i-j))),R);
   r=min(r,l);
  }
  return r;
 });
 const Wt=primes.map(W);
 const Q=[one];
 for(let j=0;j<Wt.length;j++){
  const m=[m11,m13,m17,m19,m23][j]??2;
  const A=Q.slice();
  for(let i=0;i<A.length;i++)for(let l=1;l<=m;l++){
   const q=mul(A[i],sub(one,mul(f(l),Wt[j])));
   Q[i+l]=Q[i+l]?min(Q[i+l],q):q;
  }
 }
 return {S,Q,C,R,Y,X};
}

const cap=f(434,1000), axis0=screen(2,2,3), keep=[];
for(let n=0;n<=3;n++)for(let s=0;s<=3-n;s++){
 const t=3-n-s;if(!lt(cap,sub(mul(axis0.S[s],axis0.Q[n]),prefix(axis0.C,t))))keep.push([n,s,t]);
}
if(JSON.stringify(keep)!=="[[0,1,2],[0,2,1],[0,3,0],[1,1,1],[1,2,0],[2,1,0]]")throw Error(keep);
const max=(a,b)=>lt(a,b)?b:a, U=10n**24n, smoothMixed=sub(f(1,24),f(1,35));
function fromGeom(H,D,Z,X,G,seed,deep=false){
 const P=[...new Set(seed)],C=P.map(p=>f(p-1-seed.filter(q=>q===p).length,p));
 const base=sub(sub(sub(H,div(D,f(deep?500:100))),div(Z,f(deep?294:42))),smoothMixed);
 let L=base;
 for(let i=0;i<P.length;i++)L=mul(L,sub(C[i],f(1,P[i]*(P[i]-1))));
 const q=fold([G,div(D,f(20)),div(Z,f(7)),div(Z,f(42)),div(X,f(7)),f(1,120),div(X,f(42))]);
 for(let i=0;i<P.length;i++){
  let v=div(q,f(P[i]-1));if(P.length===2)v=mul(v,C[1-i]);L=sub(L,v);
 }
 if(P.length===2)L=sub(L,div(add(q,H),f((P[0]-1)*(P[1]-1))));
 return L;
}
const shapes=(total,rems,fn)=>{const n=8-rems;for(let A=Math.ceil(total/2);A<=5;A++)
 for(let d=4-rems;d<=Math.floor(n/2);d++)for(let a=0;a<=n-2*d;a++)fn(A,total-A,a,n-2*d-a,d);};
const prod=(seed)=>[...new Set(seed)].reduce((w,p)=>mul(w,f(p-1-seed.filter(q=>q===p).length,p)),one);
const rect=(axis,S)=>{const E={5:BigInt(axis),7:571n};
 for(const p of new Set(S))E[p]=BigInt(Math.floor(1000*(p-1-S.filter(q=>q===p).length)/p));
 return f(run(E,true),U);
};
const mix0=(A,B,a,b,d)=>[[BigInt(A),2,1],[BigInt(B),0,1],[BigInt(A*(a+d-1)),2,0],[BigInt(B*b),4,0],[BigInt(B*(d-1)),0,0]];
const capGhost=(tab,A,B,den,scale,M,S)=>{
 const q=replay(tab,300,245,BigInt(A),BigInt(B),den,M,S);
 return mul(f(q.all,q.W),mul(f(q.Href,scale),prod(S)));
};
const baseTab={11:200,13:325,17:245,19:245,23:275,29:275,31:275,37:255,43:300,53:310,73:330,97:330,149:325,257:300};
const tightTab={...baseTab,17:265,19:325,29:295,37:335,47:340};
for(const [total,rems,pairs] of [[8,1,[[11,11],[13,13]]],[9,2,[[11,11],[13,13],[11,13],[11,17],[13,17]]],[7,1,[[11],[13],[17],[19]]]]){
 for(const S of pairs){const u=mul(rect(40*total,S),mul(f(4*total,175),prod(S)));
 shapes(total,rems,(A,B,a,b,d)=>{
  const H=f(A*(a+d)+B*(b+d),175),D=f(Math.max(a+d,b+d),7),Z=f(A+B,25),X=f(A,25),G=f(Math.max(A*(a+d),B*(b+d)),175);
  const L=fromGeom(H,D,Z,X,G,S);
  if(lt(u,L))return;
  if(new Set(S).size===1){
   if(S.length!==1||!lt(capGhost(baseTab,A,B,25n,175n,mix0(A,B,a,b,d),S),L))throw Error(["one seed",S,A,a]);
   return;
  }
  const T=S[0]===13?{...tightTab,11:340,17:245}:S[1]===17?{...tightTab,17:245}:tightTab;
  if(lt(capGhost(T,A,B,25n,175n,mix0(A,B,a,b,d),S),L))return;
  if(String(S)!=="11,13"||a!==0||b!==2||d!==2)throw Error(["thin pair",S,a,b,d]);
  for(const aa of [24,25])for(const dbl of [false,true]){
   const bb=44-aa;
   const M=[[7n*BigInt(aa),2,1],[7n*BigInt(bb),0,1],
     [BigInt((dbl?6:7)*aa),2,0],[BigInt((dbl?14:13)*bb),4,0],[BigInt((dbl?6:7)*bb),0,0]];
   const H=f(M.reduce((s,t)=>s+t[0],0n),6125n),D=sub(f(4,7),f(1,49)),Z=f(44,125),X=f(aa,125);
   const G=max(mul(f(bb,125),D),mul(X,sub(f(2,7),dbl?f(1,49):zero)));
   if(!lt(capGhost(T,aa,bb,125n,6125n,M,S),fromGeom(H,D,Z,X,G,S,true)))throw Error(["deep pair",aa,dbl]);
  }
 });
 }}
const candidates=[];
for(const sm of [25,35])for(let n=0;n<=2;n++){
 const L=sm===25?f(269,480):f(17,32);
 for(const p of [11,13,17,19,23])for(const q of [11,13,17,19,23]){
  if(n!==1&&p>q)continue;
  const prime=n===0?one:n===1?sub(one,W(p)):p===q?sub(one,mul(f(2),W(p))):mul(sub(one,W(p)),sub(one,W(q)));
  const mis=n===0?mul(f(1,2),add(W(p),W(q))):n===1?mul(f(1,2),W(q)):zero;
  if(!lt(cap,sub(mul(L,prime),mis)))candidates.push([sm,n,p,q]);
 }
}
const pairs=candidates.map(([sm,n,p,q])=>[sm,Math.min(p,q),Math.max(p,q)]);
if(candidates.some(x=>x[2]===23||x[3]===23)||
 JSON.stringify([...new Set(pairs.map(String))].sort())!==
 JSON.stringify(["25,11,11","25,13,13","35,11,11","35,11,13","35,11,17","35,13,13","35,13,17"]))throw Error(candidates);

~~~
