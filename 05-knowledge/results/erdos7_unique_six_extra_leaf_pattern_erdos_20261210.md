# The unique shallow six-extra pattern in Erdős #7

**PROVED.** In a hypothetical finite distinct odd cover of ternary depth at most two, every live ternary leaf with exactly six extra labels has cofactor multiset
$$
(5,5,7,7,35,35).
$$
The mod-35 labels must all occupy the same surviving mod-5 row, with the primary mod-25 label on the opposite row and a primary mod-49 label meeting the grid, as in the [double-repeat theorem](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md). Every live sibling of such a leaf needs at least **nine** extras. Here a sibling is a different mod-9 residue in the same mod-3 block. At least one sibling is live. This result is local to the shallow branch and does not solve [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## Eliminate exactly one extra at 7

Use the [activation matrix](erdos7_six_extra_double_five_and_seven_erdos_20261210.md): a six-extra leaf necessarily has two extras at 5 and at least one at 7. The earlier result settled the two-at-7 case, so assume exactly one at 7. Remove the three mod-5 classes and two mod-7 classes; the reference fractions are $2/5,5/7$. Area $J=2/7$ remains, with at least $B=1/5$ absolute Haar surviving the primary smooth labels. Indeed after the deeper pure powers the axis masses are at least $2/5-1/20$ and $5/7-1/42$; subtract the mixed reciprocal sum $1/24$ from their product. The late-primary mass is below $.393$ by the [reference calculation](erdos7_no_five_extra_leaf_erdos_20261210.md).

There are three still unassigned extras. If $s$ of them are 5,7-smooth, each costs at most $1/35$ in absolute mass, by the same marginal estimates on deeper pure powers or a direct reciprocal bound on a mixed label. The remaining $3-s$ nonsmooth extras must therefore pay more than $(7-s)/10-.393$ in conditional mass.

For pure prime $p\ge11$ charge $w(p)$, the distortion class cap. A composite nonsmooth extra charges at most $w(11)/2$: any early 5 or 7 factor incurs an additional conditional cap at most $1/2$ or $1/5$ respectively, and a composite with no early prime costs at most the weight at $143$. Thus we reduce to the following list:

| smooth extras | possible nonsmooth extras |
|---:|---|
| 3 | none can cover: the baseline smooth survivor is at least $.4$ |
| 2 | one pure prime in $\{11,13\}$ |
| 1 | two pure primes: $(11,11),(11,13),(11,17),(13,13)$ |
| 0 | three pure primes: $(11,11,p)$ for $p\in\{13,17,19,23,29,31\}$, or $(11,13,13),(11,13,17),(11,13,19)$ |
| 0 | two pure 11 extras and one composite $55$ or $65$ |

For clarity, the three-prime list follows by checking the biggest excluded sums: without an 11, use $2w(13)+w(17)$; for two 11s the largest excluded third weight is $w(37)$; for one 11 but no 13 use $w(11)+2w(17)$; for one 11 and one 13 with a larger third use $w(11)+w(13)+w(23)$. No prime can occur three times among extras. The one-composite case forces both pure primes to be 11 since $w(11)+w(13)+w(11)/2$ is too small. The composite must have just one 5-factor and one late prime from $\{11,13\}$: a higher late prime gives at most $w(17)/2$, a 7-factor gives at most $w(11)/5$, a higher 5-power at most $w(11)/10$, and a purely late composite has the cap at $143$. A higher late power or multiple late factors costs less still. All inequalities respect the distortion threshold jumps: beyond each listed prime boundary, the largest eligible prime weight is at the stated first prime.

## Exact seed bounds

Move every pure-prime extra into the reference coordinate set and remove all its pure first-digit classes, as in the [previous ordered reference replay](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md). This leaves no extra at a distorted prime except in the one-composite case. For $55$ the retained 11-axis has eight digits, so the extra costs at most $(1/2)(1/8)=1/16$. For $65$ it costs at most $w(13)/2<1/16$.

To handle the smooth labels, let $E$ be the reference prime set, $c_p$ its retained fractions and $x_p$ the remaining pure-axis fractions after deeper powers. If $u$ of the smooth extras are pure on the 5-axis and $v$ pure on the 7-axis, their further marginal costs are at most $u/25$ and $v/49$ on those axes; the other $s-u-v$ are mixed. Subtract pure charges before multiplying the axis survivors. For a mixed class use the actual remaining fractions in coordinates absent from its modulus. Summing the geometric reciprocal series and charging all mixed extras at 35 gives the exact lower bound
$$
\frac{\prod_{p\in E}x_p
-\sum_{S\subseteq E,\ |S|\ge2}\prod_{p\in S}(p-1)^{-1}\prod_{p\notin S}x_p
-\frac{s-u-v}{35}\prod_{p\in E\setminus\{5,7\}} x_p}{\prod_{p\in E} c_p}.
$$
This is multi-affine in the $x_p$, so checking vertices suffices. The sixteen certificates below include all cases of the table except the already excluded all-smooth branch. Every lower bound beats the late-primary loss, including the extra $1/16$ in the composite case. Thus exactly one extra at 7 is impossible.

## The two siblings spend more

At the unique six-extra pattern, each cofactor in $\{5,7,35\}$ has three distinct active labels, necessarily from original ternary depths 0, 1, 2. On either sibling the depth-0 and depth-1 labels both survive and remain distinct, and the depth-2 label is absent. Hence each live sibling has exactly one extra at 5 and one at 7, and at least one 5,7-smooth extra (at 35).

The [four-bank inequality](erdos7_six_extra_double_five_and_seven_erdos_20261210.md) with $a=b=1$, total eight and at least one other smooth label has maximum possible extra coverage less than $1463/2000$. In the earlier matrix the unrestricted eight-label maximum used zero smooth labels; the inherited mod-35 label prevents that option. The exact check below enumerates the four banks. No smaller total is possible by the same matrix, so each live sibling needs at least nine. The six-extra leaf is live, so no pure mod-3 class deletes its block; at most one sibling is deleted by the pure mod-9 rule.

## Exact replay

Run the rational bank/vertex block, the sibling block, and the final fixed-point block separately. The last uses the exact comparison and Rosser tail of the [reference method](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md); all reference primes precede the unseeded list, with their retained fractions rounded down to thousandths.

```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)], O=f(1), Z=f(0);
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-b*c, prod=A=>A.reduce(mul,O);
const gt=(a,b,k)=>{if(cmp(a,b)<=0n)throw Error(k);};
const init=f(393,1000), c5=f(2,5),c7=f(5,7);
const need=s=>sub(f(7-s,10),init);
const w=p=>p<25?f(10,7*p):f(100,67*p);
const su=(...a)=>a.reduce(add,Z);
const q=f(1,16), m=mul(w(11),f(1,2));
gt(need(3),Z,"all smooth");
gt(need(2),w(17),"two smooth");
gt(need(1),su(w(11),m),"one smooth composite");
gt(need(1),su(w(11),w(19)),"one smooth late upper 19");
gt(need(1),su(w(13),w(17)),"one smooth late upper 13 and 17");
for(const U of [[w(13),w(13),w(17)],[w(11),w(11),w(37)],[w(11),w(17),w(17)],
 [w(11),w(13),w(23)],[w(11),w(13),m],[w(11),m,m],[w(11),w(11),mul(f(1,2),w(17))]])
 gt(need(0),su(...U),"no smooth bank exclusion");
gt(m,f(100,49*143),"composite bank cap");
gt(sub(need(0),su(w(11),w(11))),f(100,49*143),"late composites ruled out");
gt(sub(need(0),su(w(11),w(11))),mul(f(1,5),w(11)),"7 lifts ruled out");
gt(sub(need(0),su(w(11),w(11))),mul(f(1,10),w(11)),"5-deep lifts ruled out");
gt(q,mul(f(1,2),w(13)),"residual composite 65 cap");
function vertexScreen([s,P,late,mixed]){
 const E=[5,7,...new Set(P)], n=E.length;
 const c=E.map(p=>p===5?c5:p===7?c7:f(p-1-P.filter(q=>q===p).length,p));
 const H=prod(c), goal=add(f(late,1000),mixed?q:Z);
 for(let a=0;a<=s;a++)for(let b=0;b<=s-a;b++){
  const M=s-a-b,d=E.map((p,j)=>add(f(1,p*(p-1)),j===0?f(a,25):j===1?f(b,49):Z));
  for(let k=0;k<1<<n;k++){
   const x=c.map((v,i)=>k>>i&1?sub(v,d[i]):v);let R=prod(x);
   for(let S=1;S<1<<n;S++)if(S&(S-1))
    R=sub(R,prod(E.map((p,i)=>S>>i&1?f(1,p-1):x[i])));
   R=sub(R,mul(f(M,35),prod(x.slice(2))));
   gt(div(R,H),goal,["seed vertices",s,P,late,mixed,a,b,k]);
  }
 }
}

const cases=[[0,[11,11,13],305],[0,[11,11,17],326],[0,[11,11,19],333],[0,[11,11,23],343],[0,[11,11,29],350],[0,[11,11,31],352],[0,[11,13,13],300],[0,[11,13,17],251],[0,[11,13,19],258],[1,[11,11],359],[1,[11,13],289],[1,[11,17],310],[1,[13,13],369],[2,[11],342],[2,[13],357],[0,[11,11],359,true]];
for(const c of cases)vertexScreen(c);
console.log("16 exact reference vertex screens passed");

```

```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)], Z=f(0), O=f(1);
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-b*c, sc=(k,x)=>mul(f(k),x), comp=x=>sub(O,x);
const positive=x=>cmp(x,Z)>0n?x:Z;
const tau=f(1463,2000), w5=f(4,15), w7=f(10,49);
const N=4000, banks=Array.from({length:4},()=>[]);
for(let q=11;q<=N;q+=2)if(q%3){
 let n=q, F=[];
 for(let p=5;p*p<=n;p+=2)if(n%p===0){F.push(p);while(n%p===0)n/=p;}
 if(n>1)F.push(n);
 let w=f(1,q);
 for(const p of F)w=mul(w,f(1000,p===5?750:p<25?700:p<100?670:600));
 const early=q%5===0||q%7===0;
 banks[early?(F.at(-1)<11?2:3):(F[0]===q?0:1)].push({q,w});
}
for(const bank of banks){
 bank.sort((a,b)=>cmp(b.w,a.w)>0n?1:cmp(b.w,a.w)<0n?-1:0);
 const [a,b]=bank[5].w;
 if(a**4n*BigInt(N)**3n<=b**4n)throw Error("bank tail");
}
const sums=banks.map(B=>{
 const A=[Z];for(let i=0;i<12;i++)A.push(add(A[i],B[i>>1].w));return A;
});
const P=[O];
for(let i=1;i<=12;i++){
 const j=(i-1)>>1, m=1+(i%2===0);
 P.push(mul(P[i-m],comp(sc(m,banks[0][j].w))));
}
const H=(a,b,s,c,t,p,surv=P[p])=>{
 const early=mul(comp(sc(a,w5)),comp(sc(b,w7)));
 return add(comp(mul(positive(sub(early,sums[2][s])),
                     positive(sub(surv,sums[1][c])))),sums[3][t]);
};
function* allocations(L){
 for(let s=0;s<=L;s++)for(let c=0;c<=L-s;c++)for(let t=0;t<=L-s-c;t++)
  yield [s,c,t,L-s-c-t];
}

for(const x of allocations(6))if(x[0]>=1&&cmp(H(1,1,...x),tau)>=0n)throw Error("35 sibling");
console.log("eight-extra sibling screen passed");
```

```js
function run(A){
const Y=100000,M=4096,E=10,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++) if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const J=primes.length,b=BigInt(J-1);
if(J!==9592||11n**9n>=b*4n**9n)throw Error('prime count or log bound');
const cd=(n,d)=>(n+d-1n)/d;
const hfun=p=>p===5?250:p<25?300:p<100?330:400;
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

const cases=[[0,[11,11,13],305],[0,[11,11,17],326],[0,[11,11,19],333],[0,[11,11,23],343],[0,[11,11,29],350],[0,[11,11,31],352],[0,[11,13,13],300],[0,[11,13,17],251],[0,[11,13,19],258],[1,[11,11],359],[1,[11,13],289],[1,[11,17],310],[1,[13,13],369],[2,[11],342],[2,[13],357],[0,[11,11],359,true]];
for(const [s,P,limit,mixed] of cases){
 const A={5:400n,7:714n};
 for(const p of new Set(P)) A[p]=BigInt(Math.floor(1000*(p-1-P.filter(q=>q===p).length)/p));
 const v=run(A);
 if(v*1000n>=BigInt(limit)*10n**24n)throw Error(["late loss",s,P,limit,mixed].join(":"));
 console.log(s,P,limit,mixed??false,String(v));
}
```
