# Erdős #7: one deep chart remains at type (2,1)

**Proved.** For a seven-extra live ternary leaf of a distinct odd cover with \(v_3(\operatorname{lcm})\le2\), type \((2,1)\) has no late extra. Its four extras beyond \(5,5,7\) must be \(25,25,35,35\). All three mod-25 labels (including the primary) must meet the early grid in one row, and all three mod-35 cells must be removed from the opposite row. The mod-125 primary must then meet the former row disjointly from its three mod-25 classes; the mod-49 primary must hit a column that survives in both rows. This does not yet rule out that chart or type \((2,2)\); [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. The last three banks

Use the \(2\times5\) first-digit chart after pure 5 and 7, with original area \(2/7\). The tuned late-primary bound from the [repeat-at-seven proof](erdos7_seven_extra_no_seven_repeat_screen_erdos_20261210.md), at \((400,714)\), is strictly below .375576. The same bank replay, with no coprime-to-35 composite permitted by [the previous exclusion](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md), permits only (pure late, smooth, mixed late) counts \((0,3,1),(1,3,0),(0,4,0)\). This is the same reduction independently obtained by Parmenides.

If there are four smooth extras their multiset is \(25,25,35,35\). Otherwise a missing top label costs at most \(1/140\), so even \(2/35+(5/7-1/42)/25+1/140\) cannot lower the primary smooth baseline \(1/5\) to .375576 of the grid. With three smooth labels, at most two of each cofactor can occur; if a label is not 25 or 35, the floor is at least \((1/5-2/35-1/140)/(2/7)=.475\). Even the largest pure late cap (.114) or mixed cap (.057) is then insufficient. The two smooth triples left have floors \(61/150\) for \((25,25,35)\) and \(121/300\) for \((25,35,35)\). The one late cofactor is consequently among \(11,13,17,55,65,85,95\) for the former, and \(11,13,17,19,55,65,85,95,115\) for the latter. These comparisons use \(w(p)=1/[p(1-\delta_p)]\) for pure late and \(w(p)/2\) for \(5p\), as well as the smaller cap for a 7-factor, further late divisor, or deeper early power.

## 2. Two comparisons for the marked grid

When there is a late extra, seed its late prime \(p\) by excluding its first digit *on the whole grid* and excluding a second class for the pure \(p\) primary. Complete deficits artificially if necessary. In both seeded and unseeded cases remove the mod-25 classes and mod-35 cells (including primaries); when these fail to cut the full stated number, complete the cuts artificially for now. The two surviving row masses are \(A/25,B/25\) with \(A\ge B\). After the cell removals write \(a,b,d\) for the numbers of columns present only in the larger row, only in the smaller row, and in both. The number of surviving cells is \(a+b+2d\); the number of columns is at most five.

For the first comparison use the maximum actual surviving row strip \(G\), maximum column coefficient \(Z=(A+B)/25\), maximum row count divided by seven \(D\), and maximum row mass \(X=A/25\). With \(H=[A(a+d)+B(b+d)]/175\), the early smooth survivor is bounded by \(L=H-D/100-Z/42-(1/24-1/35)\). With a late seed the expansion from the [repeat-at-seven proof](erdos7_seven_extra_no_seven_repeat_screen_erdos_20261210.md) gives the lower bound
\[
 L(P-1/[p(p-1)])
 -\frac{G+D/20+Z/7+Z/42+X/7+1/120+X/42}{p-1},\qquad P=(p-2)/p .
\]
Keep the full product of the three retained axis fractions for the upper comparison. This already closes every seeded chart except one shape at \(p=11,13,17\): \((A,B,a,b,d)=(5,3,0,3,2)\).

For the second comparison, use the *actual* grid after deleting the mod-35 cells. By permuting the second 5-digits independently within each first-digit row, make the smaller retained set a subset of the larger. In each double column merge all 5-specific terms into the larger row, preserving suffixes; in a single column the new virtual top row is just the sole surviving row. When the larger row is present, it contains all suffixes from the smaller row. As in the [five-cell compression](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md), add nonnegative aliases from absent rows if needed to obtain a common top-row tag. This leaves the top row with two possible widths, nested on every column. Move 7-specific terms into a chosen double column; on top this contains every source suffix, and all bottom cells have the same retained 5 set. Then choose a pristine second 5-digit common to all top cells and compress higher digits. Per cell the suffix laws are independent. With the meanings in the replay (0 absent, 1 full positive, 2 restricted large, 4 restricted small), the resulting unnormalized mixture is
\[
 (A,2,1),\quad(B,0,1),\quad(A(a+d-1),2,0),\quad(Bb,4,0),\quad(B(d-1),0,0),
\]
in mass units \(1/175\); a seeded \(p\)-factor simply multiplies the independent comparison variable and carries no loss at the seed itself. This calculation closes the three exceptional seeded scenarios as well: their absolute losses are below .067315, .073635, .080492 versus lower bounds above .071402, .078534, .087521. Thus **no late extra remains** at type \((2,1)\).

## 3. The one smooth grid and its deeper cuts

For the unseeded chart the second comparison excludes every arrangement except \((A,B,a,b,d)=(5,2,0,3,2)\). If any of the three initial cuts at 25 or 35 was artificial, it could have been chosen so as to avoid that arrangement: a free 25 cut can be placed in the other row, or a free 35 cut can be placed in the row with the three 25 cuts. Thus all six real cuts meet the grid in the forced positions. The wider row now has two cells; the narrower row has all five.

Next remove the actual mod-125 and mod-49 classes when they meet this grid; fill an ineffective cut by one arbitrarily placed in the corresponding surviving coordinate. If the ineffective 125 class is filled in the wider row or the ineffective 49 class in a single column, the exact check will give a contradiction. To make the second comparison with these cuts, if 125 hits the wider row, permute its second digit into one excluded from the narrowed row. The two retained 5-sets remain nested, with a shared intact second-digit branch. Choose the 7-concentration column to be a double column *not* affected at 49. It contains all the source suffixes in both virtual rows. After compressing, let \(A',B'\) be the two 5 masses in units of \(1/125\), either \((24,10)\) or \((25,9)\). The selected double column has weights \(7A',7B'\) in units of \(1/6125\). The other double column has weights \(6A',6B'\) if cut at 49, else \(7A',7B'\); the three single columns together have weight \(21B'\) if the 49 cut is double, else \(20B'\). Their modes follow the same five-component comparison. The remaining smooth loss is at most \(1/700+1/1050+(1/24-1/35)\) in absolute Haar mass: charge the pure 5 tail at depth at least four on at most five columns, the pure 7 tail at depth at least three on at most both row masses, and the remaining mixed powers separately.

The final three strict comparisons disallow 125 on the wider row and 49 in a single column. The only surviving placement is \((25,9)\) with 49 in a double column. It is a necessary placement, not a feasible chart witness.

## Reproduction

The two recurrences are the previous exact fixed-point schemes, with difference only in seed and initial law. The last block checks the bank, every legal shape, the three seeded exceptions, and the three last deep cuts. All cutoff omissions are priced by moments and the established prime-tail estimate.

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
function replay(table,lo,hi,A,B,den5,mix,seed=0){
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
for(const pp of [...(seed?[seed]:[]),...primes.filter(p=>p>=11&&p!==seed)]){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=pp===seed?BigInt(Math.floor(1000*(pp-2)/pp)):1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 if(pp!==seed)T+=cd(H,c*s)+(a<z?a:z);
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

const minScale=f(375576,1000000), B1bank=screen(2,1,4);
const alloc=[];
for(let n=0;n<=4;n++)for(let s=0;s<=4-n;s++){
 const t=4-n-s;
 if(!lt(minScale,sub(mul(B1bank.S[s],B1bank.Q[n]),prefix(B1bank.C,t))))alloc.push([n,s,t]);
}
if(JSON.stringify(alloc)!=="[[0,3,1],[0,4,0],[1,3,0]]")throw Error(alloc);
const max=(a,b)=>lt(a,b)?b:a;
const W0=10n**24n, fracMass=(a,b=a.reduce((x,y)=>x+y[0],0n),den=175n)=>f(b,den);
const dim=5, Y0=f(5,7), M0=sub(f(1,24),f(1,35));
const P32={280:{11:439,13:471,17:491,19:497},320:{11:390,13:419,17:436,19:442,23:452}};
function baseGeom(A,B,a,b,d){
 const H=f(A*(a+d)+B*(b+d),175), D=f(Math.max(a+d,b+d),7),Z=f(A+B,25),
       X=f(A,25), G=f(Math.max(A*(a+d),B*(b+d)),175);
 const L=sub(sub(sub(H,div(D,f(100))),div(Z,f(42))),M0);
 return {H,D,Z,X,G,L};
}
function seededLower(t,p){
 const {H,D,Z,X,G,L}=t;
 const C0=fold([G,div(D,f(20)),div(Z,f(7)),div(Z,f(42)),div(X,f(7)),f(1,120),div(X,f(42))]);
 return sub(mul(L,sub(f(p-2,p),f(1,p*(p-1)))),div(C0,f(p-1)));
}
function shapeList(total,remove,fn){
 const count=10-remove;
 for(let A=Math.ceil(total/2);A<=5;A++)
 for(let d=5-remove;d<=Math.floor(count/2);d++)
 for(let a=0;a<=count-2*d;a++)fn(A,total-A,a,count-2*d-a,d);
}
function mixture(A,B,a,b,d){
 A=BigInt(A);B=BigInt(B);
 return [[A,2,1],[B,0,1],[A*BigInt(a+d-1),2,0],[B*BigInt(b),4,0],[B*BigInt(d-1),0,0]];
}
const critical=(A,a,b,d)=>A===5&&a===0&&b===3&&d===2;
for(const [total,remove,axis,plist] of [[7,2,280,[11,13,17,19]],[8,3,320,[11,13,17,19,23]]]){
 for(const p of plist){
  const P=f(p-2,p),F=mul(f(axis,1000),Y0),U=f(P32[axis][p],1000);
  if(run({5:BigInt(axis),7:714n,[p]:BigInt(Math.floor(1000*(p-2)/p))},true)*1000n>=W0*BigInt(P32[axis][p]))throw Error("seed cap");
  shapeList(total,remove,(A,B,a,b,d)=>{
   const g=baseGeom(A,B,a,b,d),L=seededLower(g,p);
   if(lt(mul(mul(U,F),P),L))return;
   if(axis!==320||!critical(A,a,b,d)||p>17)throw Error(["unexpected seed shape",p,A,a,b,d]);
   const q=replay(table,300,280,BigInt(A),BigInt(B),25n,mixture(A,B,a,b,d),p);
   if(!lt(mul(f(q.all,q.W),mul(g.H,P)),L))throw Error(["seed precise",p,A,a,b,d]);
  });
 }
}
shapeList(7,3,(A,B,a,b,d)=>{
 if(critical(A,a,b,d))return;
 const g=baseGeom(A,B,a,b,d);
 const q=replay(table,300,280,BigInt(A),BigInt(B),25n,mixture(A,B,a,b,d));
 if(!lt(mul(f(q.all,q.W),g.H),g.L))throw Error(["all-smooth shape",A,a,b,d]);
});
for(const [A,B,doub] of [[24n,10n,false],[24n,10n,true],[25n,9n,false],[25n,9n,true]]){
 if(A===25n&&doub)continue; // the remaining branch
 const names=[[7n*A,2,1],[7n*B,0,1],[(doub?6n:7n)*A,2,0],
              [(doub?21n:20n)*B,4,0],[(doub?6n:7n)*B,0,0]];
 const q=replay(table,300,280,A,B,125n,names);
 const H=f(q.Href,6125), L=sub(sub(sub(H,f(1,700)),f(1,1050)),M0);
 if(!lt(mul(f(q.all,q.W),H),L))throw Error(["deep shape",String(A),doub]);
}

~~~
