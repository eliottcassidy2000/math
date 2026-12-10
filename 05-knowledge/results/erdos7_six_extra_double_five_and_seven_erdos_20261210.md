# Erdős #7: six-extra leaves must double at 5 and repeat 7

**PROVED.** In a hypothetical finite distinct odd covering system of ternary depth at most two, fix a live residue mod 9 (one not covered by a pure power of 3). Project onto the 3-free coordinates, merge identical labels, and keep one per cofactor as primary. Let $a,b$ be the counts of extra labels at cofactors 5 and 7. The total number of extras is bounded below by this matrix:

| $a\backslash b$ | 0 | 1 | 2 |
|---:|---:|---:|---:|
| 0 | 13 | 11 | 9 |
| 1 | 10 | 8 | 7 |
| 2 | 7 | 6 | 6 |

In particular six extras require a double at 5 and a repeat at 7; at most one leaf can double at 5. For 5, 6, 8, 9 live leaves the total activations of extra labels are at least 45, 58, 84, 97, or at least 57, 70, 96, 109 if 5 does not genuinely repeat. These are activation counts, not distinct cofactor counts. No bound on the depths at 5 or 7 is imposed, and [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## Stratify the discard bill

Use the [primary-only measure](erdos7_weighted_ternary_collision_debt_erdos_20261210.md) and its weights $w(q)$, under which the extras must cover more than $1463/2000$. After the two pure first-prime groups of extras, the conditional 7-cap given the full 5-coordinate gives survivor mass at least $r=(1-aw(5))(1-bw(7))$. Split the other extras into $s$ 5,7-smooth labels, $c$ composites coprime to 35, $t$ nonsmooth labels sharing a prime with 35, and $p$ primes at least 11. Write $S(s),C(c),T(t)$ for the sums of the corresponding largest weights with each cofactor allowed twice (only three original ternary depths are possible). Removing the smooth labels leaves early-coordinate mass at least $(r-S(s))_+$. At every full early-coordinate pair the conditional survival against the coprime labels is at least $(P(p)-C(c))_+$, with $P(p)$ the prime slab product from the largest weights, filling the strongest primes twice before spending an odd leftover singly. The product consists of factors $1-m_\ell w(\ell)$, $0\le m_\ell\le2$. Moving a nonempty group to a heavier unused prime helps, combining two singles at the heavier prime helps, and having the double on the heavier of a double-single pair helps (difference $w_{\rm light}-w_{\rm heavy}$). These operations prove the optimum for this relaxation. Finally charge the early-dependent nonsmooth labels unconditionally. The full covered fraction is thus at most
$$
1-(r-S(s))_+(P(p)-C(c))_++T(t).
$$
The early and late factors are conditional bounds, not an assumption of independence. In particular a smooth extra is not charged on the part already lost to the later slabs.

Enumerating bank counts below the tabulated minima verifies everything except the [previously excluded five-extra leaves](erdos7_no_five_extra_leaf_erdos_20261210.md) and six extras with $(a,b)=(2,0)$. In that last case the only surviving allocations have $s=2,3,4$, $p=4-s$, $c=t=0$. If $p=2$ both primes must be 11: the best alternative is one each of 11 and 13, which fails the inequality. If $p=1$ it must also be 11. This exhausts the possible extras.

## Close the remaining six-label branch with no repeat at 7

As in the [five-extra argument](erdos7_no_five_extra_leaf_erdos_20261210.md), keep the full early coordinates, conditioning their product Haar reference on the complement of the pure first-digit classes. The remaining 5-axis mass is $2/5$. At 7 remove the sole pure class (or one artificial class if there is none) to keep $6/7$. A necessary cover must also cover this restricted domain. For $s=2,3$ also remove the $1+p$ pure 11 classes to keep $h=(6+s)/11$. For $s=4$ do not condition at 11. Run distortion only at the later primes, with one primary per original cofactor having a later prime. The same comparison applies with reference caps $1/(c_\ell\ell^e)$ for retained Haar fractions $c_\ell$, and later distortion leaves the joint reference marginal unchanged. The exact late-primary loss bounds below are respectively less than $.321,.305,.352$.

In the 5,7 rectangle the primaries with no other prime leave absolute mass at least
$$
(2/5-1/20)(6/7-1/42)-1/24=1/4.
$$
The subtractions are the geometric reciprocal sums of deeper pure powers and of all mixed powers. Extra pure powers can be subtracted before multiplying the two axis survivors, costing at most $(5/6)/25=1/30$ for a mod-25 extra, at most $(5/6)/125$ for other pure 5-powers and at most $(7/20)/49$ for pure 7-powers. A mixed extra costs at most $1/35$. There are at most two mod-25 extras, so the new absolute survivor is at least $U=1/4-2/30-(s-2)/35$. The rectangle has mass $12/35$. For $s=4$, $U/(12/35)>.352$.

For $s=2,3$, the deeper pure 11 rules cost at most $1/110$ on that axis. All mixed primaries involving 11 and 5 or 7 cost at most
$$
\frac1{10}\left(\frac{6/7}{4}+\frac{2/5}{6}+\frac1{24}\right)=\frac{271}{8400}
$$
in absolute Haar measure: apply the retained early fraction on any absent 5 or 7 coordinate, then sum the geometric series. The resulting conditional survivor is at least $(U(h-1/110)-271/8400)/((12/35)h)$, above $.398$ and $.331$ respectively. Each exceeds its late-primary bound, so no six-extra leaf with $(a,b)=(2,0)$ can cover.

## Global placement and replay

For each early prime, the activation vector is dominated by one full mod-3 block of live leaves plus one leaf, possibly inside the block. Without the bare modulus the vector is dominated by one leaf, and without repetition it is zero. The four live shapes are $(3,2),(3,3),(3,3,2),(3,3,3)$ up to permutation. Minimize the sums of the matrix entries over the dominating vectors. If neither early prime occurs as a bare modulus the bounds become $60,73,99,112$; if neither repeats they are $65,78,104,117$.

The weight-bank tail uses $w(q)\le q^{-3/4}$ as in the [earlier exact check](erdos7_shallow_ternary_geometric_mean_repeating_budget_20261210.md). The moment code is the [previous replay](erdos7_no_five_extra_leaf_erdos_20261210.md) with one optional early coordinate. The values 857, 727 and 818 round reference fractions down and hence density caps up. All moment bounds are in units of $10^{-24}$.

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
const d=[[13,11,9],[10,8,7],[7,6,6]];
for(let a=0;a<=2;a++)for(let b=0;b<=2;b++)for(let n=a+b;n<d[a][b];n++){
 if(a===2&&n===5 || a===2&&b===0&&n===6)continue; // prior theorem / second screen
 for(const x of allocations(n-a-b))if(cmp(H(a,b,...x),tau)>=0n)
  throw Error(["matrix",a,b,n,x]);
}
const cfg=[...allocations(4)].filter(x=>cmp(H(2,0,...x),tau)>=0n);
if(JSON.stringify(cfg)!=="[[2,0,0,2],[3,0,0,1],[4,0,0,0]]")throw Error("six");
const p11=banks[0][0].w,p13=banks[0][1].w;
if(banks[0][0].q!==11||banks[0][1].q!==13)throw Error("bank order");
if(cmp(comp(sc(2,p13)),mul(comp(p11),comp(p13)))<0n)throw Error("two 13s");
if(cmp(H(2,0,2,0,0,2,mul(comp(p11),comp(p13))),tau)>=0n||
   cmp(H(2,0,3,0,0,1,comp(p13)),tau)>=0n)throw Error("11 not forced");
const core=f(12,35), mixed11=f(271,8400); // (6/7 /4 + 2/5 /6 + 1/24)/10
const lateCaps=[321,305,352];
for(let s=2;s<=4;s++){
 const U=sub(sub(f(1,4),f(2,30)),f(s-2,35)), h=f(6+s,11);
 const survivor=s===4?div(U,core):div(sub(mul(U,sub(h,f(1,110))),mixed11),mul(core,h));
 if(cmp(survivor,f(lateCaps[s-2],1000))<=0n)throw Error(["survivor",s]);
}
const totals=[];
for(const blocks of [[3,2],[3,3],[3,3,2],[3,3,3]]){
 const B=blocks.flatMap((n,j)=>Array(n).fill(j)), I=B.map((_,i)=>i);
 const A=blocks.flatMap((_,k)=>I.map(i=>I.map(j=>Number(B[j]===k)+Number(i===j))));
 const K=[I.map(()=>0)], U=I.map(i=>I.map(j=>Number(i===j)));
 const min=(a,b)=>Math.min(...a.flatMap(x=>b.map(y=>I.reduce((s,j)=>s+d[x[j]][y[j]],0))));
 totals.push([min(A,A),min(K,A),min(K,K),min(U,U)]);
}
if(JSON.stringify(totals)!=="[[45,57,65,60],[58,70,78,73],[84,96,104,99],[97,109,117,112]]")
 throw Error(JSON.stringify(totals));
console.log(d,totals);

```

```js
function run(G7,G11=null){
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
for(const pp of primes) if(pp>=5){
 const p=BigInt(pp), h=BigInt(hfun(pp)), lossC=1000n-h, c=pp===5?400n:pp===7?G7:pp===11&&G11!==null?G11:lossC, s=p-1n;
 let k1=0n,k3=0n,sc=0n;
 for(const [d,w] of V){const x=BigInt(d),v=1000n*x-h*s;
   k1+=x*w;k3+=x*x*x*w;if(v>0n)sc+=v*w;
 }
 if(k1>m1||k3>m3)throw Error('moments');
 const a=cd((m1-k1)*1000n,c*s),
       z=cd((m3-k3)*4000000000n,27n*c*h*h*s**3n);
 if(pp>=11&&(pp!==11||G11===null)) total+=cd(sc,c*s)+(a<z?a:z);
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

const values=[run(857n,727n),run(857n,818n),run(857n)];
const expected=[320096492951361379229985n,304037144675476354885383n,351248886631727797878888n];
const up=[321n,305n,352n];
if(values.some((v,i)=>v!==expected[i]||1000n*v>=up[i]*10n**24n))throw Error("late bounds");
console.log(values.map(String));
```
