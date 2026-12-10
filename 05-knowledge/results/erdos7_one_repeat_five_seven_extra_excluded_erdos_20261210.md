# Erdős #7: joint smooth and prime-slab screen on shallow leaves

**PROVED.** In a hypothetical distinct odd covering system with ternary depth at most two, take any live leaf and merge identical projected congruences. Write \(a,b\) for its extra labels at cofactors 5 and 7, keeping one primary per original 3-free cofactor. The following are necessary lower bounds on its *total* extra labels:

| \(a\backslash b\) | 0 | 1 | 2 |
|---|---:|---:|---:|
| 0 | 14 | 13 | 12 |
| 1 | 11 | 11 | 10 |
| 2 | 7 | 7 | 7 |

In particular, only the unique leaf doubling at 5 can have seven, eight, or nine extras; its existence is not asserted. This supersedes the exceptional \((1,2)\) seven-extra branch [localized by Heraclitus](https://github.com/eliottcassidy2000/math/commit/58b181c7d5f2171e6b159245c778e683b7d69e82) and independently narrows the \((1,1)\) branch of [Gauss's fiber screen](https://github.com/eliottcassidy2000/math/commit/575da877a4b7d16c2c42d842c872c5aee24b1646). The four live-leaf shapes with 5, 6, 8, 9 leaves now require at least **54, 67, 95, 109** extra activations, respectively. This is not a solution to unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## Keep the conditional slab product after removing smooth classes

Exclude all first-digit residues appearing at 5 and 7. If a prime has no pure class, exclude one artificial residue, so the reference always has marginal Haar fractions \(X=(4-a)/5,\ Y=(6-b)/7\). Its early law is the product of the restricted uniform measures. As in the [five-extra screen](erdos7_no_five_extra_leaf_erdos_20261210.md), run distortion only on primes \(\ge11\), with one primary per original 3-free cofactor, and retain the early law. Primary-only late loss has the upper bound \(U\) below, using comparison multipliers with denominators \(X,Y\) rounded down to thousandths. A late prime has conditional class cap \(1/[(1-\delta_p)p^e]\) given all preceding coordinates, also under the final distorted measure because subsequent steps preserve those marginals.

Write \(s,n,t\) for the numbers of further extras at smooth cofactors, at pure late primes (first powers), and at all other cofactors, respectively, so \(s+n+t=k\). Separate the \(s\) smooth extras into \(i\) pure 5-powers, \(j\) pure 7-powers, and the remaining mixed powers. Each cofactor has no more than two extra labels. Let \(A_p(j)\) be the sum of the \(j\) largest reciprocals of pure powers \(p^e\), \(e\ge2\), with two copies per power. Let \(M(m)\) be the sum of the \(m\) largest reciprocals of mixed \(5^e7^f\), \(e,f\ge1\), also with two copies. Inside the rectangle, the smooth survivor, as a proportion of the reference law, is at least
\[
 S(s)=\min_{i+j\le s}\frac{\big[(X-1/20-A_5(i))_+(Y-1/42-A_7(j))_+
                  -1/24-M(s-i-j)\big]_+}{XY}.
\]
The two pure primary costs are geometric series; the mixed primary cost is at most \(1/24\) before dividing by \(XY\).

At each fixed early coordinate, the \(n\) pure late prime extras simultaneously leave conditional survival at least \(P(n)\). This is the product of factors \(1-m_p/[(1-\delta_p)p]\), using the strongest primes twice each, with the last used prime singly if needed. The product follows by iterating the conditional cap in prime order, not by asserting that the distorted late coordinates are independent. For its minimum, among two nonfull groups a split pair costs less survival if the two labels are merged on the heavier prime; likewise when splitting three labels between two primes, moving the double to the heavier one minimizes survival. Swapping occupied and unoccupied weights puts the strongest available primes first. Thus the surviving mass after *both* smooth classes and pure late extras is at least \(S(s)P(n)\), not \(S(s)-(1-P(n))\).

Finally let \(C(t)\) be the sum of the \(t\) largest cap weights of the non-pure-late-prime nonsmooth cofactors, counted twice each. For a cofactor \(q\), the weight is \(1/q\) times one multiplier per prime divisor: \(1/X\) at 5, \(1/Y\) at 7, and \(1/(1-\delta_p)\) at a late prime. This bound again follows by conditioning in prime order. Remove these \(t\) extras and then all late primaries by union bounds. A sufficient contradiction is therefore
\[
 \min_{s+n+t=k}\{S(s)P(n)-C(t)\}>U.
\]
The minimum is nonincreasing in \(k\), since an extra count can always be spent in the last bank. In the table \(L\) is a strict lower bound for that minimum, and \(U\) a strict upper bound for primary loss. The bottom row of the main table inherits the [six-extra exclusion](erdos7_six_extra_excluded_ghost_cell_erdos_20261210.md).

| \((a,b)\) | Largest \(k\) excluded here | \(U\) | \(L\) |
|---|---:|---:|---:|
| (0,0) | 13 | .202 | .205 |
| (0,1) | 11 | .226 | .247 |
| (0,2) | 9 | .263 | .290 |
| (1,0) | 9 | .252 | .266 |
| (1,1) | 8 | .282 | .292 |
| (1,2) | 6 | .327 | .340 |

For the activation totals, apply the [dominating block-plus-leaf enumeration](erdos7_six_extra_double_five_and_seven_erdos_20261210.md): each early prime's extras are dominated by the indicator of a full ternary block plus the indicator of one leaf, allowing coincidence. Each revised row and column is nonincreasing. Minimizing over those pairs of vectors therefore yields the stated global lower bounds.

## Exact replay

The first block checks the bank bounds and placement. For the nonsmooth bank, the omitted \(q>4000\) have weight at most \(q^{-3/4}/(XY)\), since \(1/(1-\delta_p)\le p^{1/4}\) for each late prime. To generate \(P(n)\) up to 13, the first seven late primes suffice: the caps through 23 decrease, the change at 29 or 101 does not make the cap exceed that at 23, and after 31 no late prime is stronger than 31. The second block is the known fixed-point replay with the generalized reference caps; its rounding and prime-tail estimate are as in the five-extra proof. Neither computation assumes bounds on the 5- or 7-adic depths.

~~~js
const f=(n,d=1)=>[BigInt(n),BigInt(d)], one=f(1), zero=f(0);
const add=([a,b],[c,d])=>[a*d+c*b,b*d], sub=([a,b],[c,d])=>[a*d-c*b,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-c*b, pos=x=>cmp(x,zero)<0n?zero:x;
const lt=(a,b)=>cmp(a,b)<0n, min=(a,b)=>lt(a,b)?a:b;
const fold=A=>A.reduce(add,zero), prefix=(A,k)=>fold(A.slice(0,k));
const dup=A=>A.sort((a,b)=>lt(a,b)?1:lt(b,a)?-1:0).flatMap(x=>[x,x]);
const primes=[11,13,17,19,23,29,31];
const W=p=>f(1000,p*(p<25?700:p<100?670:600));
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
if(!lt(f(1n,5n**9n*7n),M[12]))throw Error("mixed tail");
function screen(a,b,k){
 const X=f(4-a,5),Y=f(6-b,7),R=mul(X,Y);
 const later=[];
 for(let q=11;q<=N;q+=2)if(q%3){
  const F=factors(q);
  if(F.at(-1)<11||F[0]===q)continue;
  let v=f(1,q);
  for(const p of F)v=mul(v,p===5?div(one,X):p===7?div(one,Y):f(1000,p<25?700:p<100?670:600));
  later.push(v);
 }
 const C=dup(later);
 const [g,h]=mul(R,C[12]);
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
 let r=one;
 for(let n=0;n<=k;n++)for(let s=0;s<=k-n;s++)
  r=min(r,sub(mul(S[s],P(n)),prefix(C,k-n-s)));
 return r;
}
const grid=[
 [0,0,13,202,205], [0,1,11,226,247], [0,2,9,263,290],
 [1,0,9,252,266], [1,1,8,282,292], [1,2,6,327,340]
];
for(const [a,b,k,U,L] of grid) {
 const v=screen(a,b,k);
 if(!lt(f(U,1000),f(L,1000))||!lt(f(L,1000),v))throw Error([a,b,k,U,L]);
}
const d=[[14,13,12],[11,11,10],[7,7,7]], debt=[];
for(const shape of [[3,2],[3,3],[3,3,2],[3,3,3]]){
 const B=shape.flatMap((n,j)=>Array(n).fill(j));
 const A=B.flatMap((_,i)=>shape.map((_,j)=>B.map((z,k)=>Number(z===j)+Number(k===i))));
 debt.push(Math.min(...A.flatMap(u=>A.map(v=>u.reduce((s,x,i)=>s+d[x][v[i]],0)))));
}
if(String(debt)!=="54,67,95,109")throw Error(debt);
console.log(debt);
~~~

~~~js
function run(G5,G7){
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
 const p=BigInt(pp), h=BigInt(hfun(pp)), lossC=1000n-h, c=pp===5?G5:pp===7?G7:lossC, s=p-1n;
 let k1=0n,k3=0n,sc=0n;
 for(const [d,w] of V){const x=BigInt(d),v=1000n*x-h*s;
   k1+=x*w;k3+=x*x*x*w;if(v>0n)sc+=v*w;
 }
 if(k1>m1||k3>m3)throw Error('moments');
 const a=cd((m1-k1)*1000n,c*s),
       z=cd((m3-k3)*4000000000n,27n*c*h*h*s**3n);
 if(pp>=11) total+=cd(sc,c*s)+(a<z?a:z);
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

const checks=[[800n,857n,202n],[800n,714n,226n],[800n,571n,263n],
              [600n,857n,252n],[600n,714n,282n],[600n,571n,327n]];
for(const [g5,g7,u] of checks)
 if(1000n*run(g5,g7)>=u*10n**24n)throw Error([g5,g7,u]);
~~~

Archive connections: [July's balanced lift–Helly nerve](https://github.com/eliottcassidy2000/math/commit/085c4077064fc977b8fe97a7cc1d3e8b54145aff) warns that local overlaps do not justify a common intersection; here the slab product instead uses a cap uniform in the *entire* preceding address. [November's tensor/primorial port work](https://github.com/eliottcassidy2000/math/commit/00f55b6c70a43b10ef9e4763a8f5b9aefd97c3c3) keeps interface residues through recurrence; here the 5,7 address survives through all late stages. [Joint tournament residue switches](https://github.com/eliottcassidy2000/math/commit/b546a1a059f21c4dd7c60a044aaf8d4a8f7580f6) keep several output controls until simultaneous feasibility is checked; here the smooth, first-power and other banks are optimized together. These are methodological analogies, not tournament reductions of the covering problem.
