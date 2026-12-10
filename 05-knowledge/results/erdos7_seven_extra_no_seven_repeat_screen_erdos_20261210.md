# Erdős #7: seven extras force a repeat at 7

**Proved.** On any live ternary leaf of a distinct odd cover with \(v_3(\operatorname{lcm})\le2\), seven extra labels require a double at 5 and at least one extra at 7. In particular type \((2,0)\) is now excluded even when one pure mod-7 label is active. Together with [Gauss's missing-axis screen](https://github.com/eliottcassidy2000/math/commit/486257262633b20c0a36ea1acfb97255cc43e1b5), this leaves only \((2,1)\) and \((2,2)\), and [neither can use a coprime-to-35 composite extra](erdos7_seven_extra_coprime_composite_excluded_erdos_20261210.md). This is not an exclusion of all seven-extra leaves or a solution to [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## 1. Force the residual chart

Use the \(2\times6\) Haar grid of absolute area \(12/35\) after removing the three mod-5 labels and one mod-7 label (artificial if absent). The conditional late-primary upper bound is .337, using the threshold table previously applied to the [double-repeat charts](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md) with the new reference caps. Its exact output in units of \(10^{-24}\) is \(336666263266511611821257\).

Three banks split the five remaining extras: \(n\) are pure late primes, \(s\) are 5,7-smooth, and \(t\) share 5 or 7 and have a late prime. The coprime-composite case is excluded by the linked proof. The [joint slab product](erdos7_one_repeat_five_seven_extra_excluded_erdos_20261210.md) gives a lower bound \(S(s)P(n)-C(t)\) for the residual conditional mass to be covered by primaries. Pure-prime capacities are two each; the dynamic program minimizes their product under the actual threshold table. In \(C(t)\), weights are obtained by multiplying the reciprocal of the cofactor by the corresponding distinct-prime inverse caps. The exact bank replay below leaves only \((n,s,t)=(0,4,1),(1,4,0)\). In particular **all-smooth is impossible**, even if all five smooth extras take their most favorable geometric positions.

The smooth labels must be \(25,25,35,35\): if at least one is different, their total absolute smooth charge is at most \(2/30+1/35+1/140\). Here \(1/30\) is the pure-25 marginal charge; any other pure or mixed smooth label except 35 costs at most \(1/140\). Subtract from the smooth baseline \(1/4\) and divide by \(12/35\); even the strongest lone prime loss or mixed loss cannot get the result down to .337. The exact conditional smooth lower bound with two each of 25 and 35 is \(53/144\). The final extra is now either 11 or 13, or one of \(55,65,85,95\). Indeed a first-power late prime at least 17 has cap at most \(w(17)\), and an extra \(5p\) with \(p\ge23\) has cap bounded by \(w(23)/2\), with \(w(p)=1/[(1-\delta_p)p]\). All other allowed mixed extras have cap no more than \(0.114/6\): a 7-factor alone has first-digit fraction at most \(1/6\), a deeper 5-factor or product of both early primes gives at most \(1/10\), and any extra factor or exponent on the late portion of \(5p^e\) only makes its cap smaller.

## 2. Remove one late digit even if its label was mixed

Let \(p\in\{11,13,17,19\}\) be the final extra's late prime. Keep the CRT reference that removes the primary pure mod-\(p\) class and the final extra's mod-\(p\) class, on **all** early addresses. If one class is absent, repeated or ineffective, complete the two-class removal arbitrarily. This restricted domain still must be covered. Likewise remove all three mod-25 classes (primary and extras) and all three mod-35 cells (primary and extras), completing any deficits with artificial cuts *in the grid*. All actual labels at those cofactors are now inactive. The 5-fraction before cell deletions is \(7/25\), the 7-fraction \(6/7\), and the \(p\)-fraction \(P=(p-2)/p\). Keep the uncut product of these three fractions as the reference for later-primary distortion, charging the three mod-35 cells in the survivor, not in the recurrence. Process these three axes first, then distort the remaining primes in ascending order.

Write \(u_0,u_1\) for the two residual 5-row masses \((5-i)/25,(2+i)/25\), where \(0\le i\le3\) counts the removed mod-25 classes in the first row. For the three deleted mod-35 cells, let \(d_r\) count the retained columns of row \(r\), and let \(z_c\) be the sum of \(u_r\) in retained cells of column \(c\). Define
\[
 H=\tfrac17\sum_c z_c,\quad D=\tfrac17\max_r d_r,\quad
 Z=\max_c z_c,\quad G=\tfrac17\max_r u_r d_r,\quad X=\max_r u_r .
\]
Here \(H\) is the surviving absolute 5,7 Haar mass before deeper cuts. The remaining 5,7-smooth survivor is at least
\[
 L=H-D/100-Z/42-(1/24-1/35).
\]
Indeed deeper pure 5-powers live in one row and sum to \(1/100\), and deeper pure 7-powers live in one column and sum to \(1/42\). Subtract the higher mixed reciprocal sum separately.

Pure deeper \(p\)-powers leave at least \(P-1/[p(p-1)]\) on their independent axis. The sum of absolute charges for primaries involving \(p\) and some early prime is at most
\[
 \frac{G+D/20+Z/7+Z/42+X/7+1/120+X/42}{p-1}.
\]
To verify the numerator, the \(5^e\)-only early tags with exponent \(e=1\) hit one surviving row (mass at most \(G\)); those with \(e\ge2\) cost at most \(D/20\). The corresponding 7-only tags give \(Z/7+Z/42\). For mixed early tags, split \((e_5,e_7)\) into \((1,1)\), \((\ge2,\ge1)\), and \((1,\ge2)\); their prices are \(X/7,\ 1/120,\ X/42\) respectively. These are upper bills on the domain after the marked cuts, before any unmarked cuts, so no independence of overlapping rules is assumed.

The smooth survivor in the expanded reference is bounded below by subtracting that charge from \(L(P-1/[p(p-1)])\), then dividing by \((6/25)P\). Check the four row splits and 220 marked cell triples. In each column of the following table this lower bound beats the primary-only distortion bound for the remaining primes:

| Seed \(p\) | 11 | 13 | 17 | 19 |
|---|---:|---:|---:|---:|
| Strict smooth lower bound | .408 | .431 | .458 | .466 |
| Strict primary upper bound | .394 | .425 | .442 | .447 |

The late extra disappeared when fixing its one prime digit, and no other extras survive in the distorted primes. This proves the claimed exclusion. The placement bound matters: subtracting all \(p\)-mixed labels at their unrestricted full-grid price would not suffice.

## Exact replay

The first block verifies the bank allocations and all marked placements (880 per late seed). The second uses the established downward-mass, upward-moment recurrence with threshold table unchanged, and verifies the numerical upper bounds including the same prime-tail estimate. Factors of the supplied axis caps are rounded down at 7 and \(p\).

~~~js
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
const up=f(337,1000), K=5, screen0=screen(2,0,K), live=[];
for(let n=0;n<=K;n++)for(let s=0;s<=K-n;s++){
 const t=K-n-s;
 if(!lt(up,sub(mul(screen0.S[s],screen0.Q[n]),prefix(screen0.C,t))))live.push([n,s,t]);
}
if(JSON.stringify(live)!=="[[0,4,1],[1,4,0]]")throw Error(live);
const B0=f(53,144);
const rejectSmooth=div(sub(f(1,4),add(add(f(2,30),f(1,35)),f(1,140))),f(12,35));
if(!lt(up,sub(rejectSmooth,f(57,1000)))||!lt(up,mul(rejectSmooth,sub(one,f(114,1000)))))
 throw Error("smooth pattern");
if(!lt(up,mul(B0,sub(one,W(17))))||!lt(up,sub(B0,mul(f(1,2),W(23))))||
   !lt(up,sub(B0,f(114,6000))))throw Error("late cofactors");
const max=(a,b)=>lt(a,b)?b:a;
const primes31=[11,13,17,19];
const upper=[394,425,442,447],lower=[408,431,458,466];
for(let j=0;j<4;j++){
 const p=primes31[j], P=f(p-2,p);let v=one;
 for(let i=0;i<=3;i++)for(let m=0;m<4096;m++){
  if(m.toString(2).replaceAll("0","").length!==3)continue;
  const x=[f(5-i,25),f(2+i,25)],n=[0,0],col=[];
  for(let c=0;c<6;c++){let y=zero;
   for(let r=0;r<2;r++)if(!(m&(1<<(6*r+c)))){n[r]++;y=add(y,x[r]);}
   col.push(y);
  }
  const X=max(x[0],x[1]),Z=col.reduce(max,zero),D=f(Math.max(...n),7),
        G=div(max(mul(x[0],f(n[0])),mul(x[1],f(n[1]))),f(7));
  const H=div(fold(col),f(7));
  const early=sub(sub(sub(H,div(D,f(100))),div(Z,f(42))),sub(f(1,24),f(1,35)));
  const charge=div(fold([G,div(D,f(20)),div(Z,f(7)),div(Z,f(42)),
                       div(X,f(7)),f(1,120),div(X,f(42))]),f(p-1));
  const l=div(sub(mul(early,sub(P,f(1,p*(p-1)))),charge),mul(f(6,25),P));
  v=min(v,l);
 }
 if(!lt(f(lower[j],1000),v)||!(lower[j]>upper[j]))throw Error([p,lower[j]]);
}

~~~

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


const U31=[337,394,425,442,447], P31=[0,11,13,17,19];
for(let i=0;i<P31.length;i++){
 const p=P31[i], A={5:p?280n:400n,7:857n};
 if(p)A[p]=BigInt(Math.floor(1000*(p-2)/p));
 if(run(A,true)*1000n>=BigInt(U31[i])*10n**24n)throw Error(["primary",p]);
}
~~~
