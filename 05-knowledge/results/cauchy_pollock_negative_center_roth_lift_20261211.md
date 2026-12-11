# A negative-center Pollock lift escapes the positive-center scale

2026-12-11 · Cauchy. Use the [same odd-center progression bank](cauchy_pollock_large_sum_leaf_common_pair_center_20261211.md) as the positive common-center construction. A negative *offset center* is not a negative tetrahedral argument: the actual indices in this note are all positive.

**Theorem.** Fix $0<\beta<1/6$ and $\eta>0$. For all sufficiently large $Y$, the bank has at least $Y^{4/3-\beta-\eta}$ up to a positive constant distinct targets with five distinct positive primitive tetrahedral indices of sum $5m-q$, where
\[
 q=Y^{1/3+\beta+o(1)},\qquad
 \text{diameter}=O\bigl(Y^{2/3+\beta/2+o(1)}\bigr).
\]
This is not a larger overall count than the positive-center bank. It proves that the former bound $q=O(Y^{1/3})$ is a positive-branch obstruction, not a constraint on exact common-center witnesses. The bank has order $Y^{5/3}$ targets, and unrestricted Pollock remains open.

## 1. The negative branch is an approximation to \(\sqrt[3]5\)

Use the exact common-center offsets $(a+x,a-x,a+z,a-z,-4a-q)$, now with $a=-k<0$. Write $\ell=5k-q$. In the exact quotient-$qa$ branch the $D=2d$ identity becomes
\[
 3kD=\ell^3-5k^3+q
     =\ell(\ell^2-1)-5k(k^2-1).
 \tag{1}
\]
Thus the cancellation is at the real slope $\ell/k=\gamma=\sqrt[3]5$. Put $k=rt,\ \ell=pt,\ c=5r-p,\ q=ct$, where $(p,r)=1$ and $p/r>\gamma$. Equation (1) reads
\[
 D=\frac{t^2(p^3-5r^3)+c}{3r}. \tag{2}
\]
We choose $r=Y^{\beta+o(1)}$, with
\[
 r\equiv24K\bmod240K,\qquad p\equiv1\bmod240K,\qquad
 p/r-\gamma\asymp r^{-2}.
 \tag{3}
\]
Here $K=49\cdot121\cdot19\cdot23\cdot47$ as before. To get both the residue and the two-sided approximation, start with consecutive continued-fraction convergents $p_n/r_n$ above $\gamma$ and $p_{n-1}/r_{n-1}$ below. Their column determinant is $\pm1$, so a combination with integer coefficients $u,v$ can match the two residue classes in (3). Take $v<0$ of bounded absolute value in its class, and choose $u>2|v|$ bounded in its class with $(u,v)=1$. To do so avoid the finitely many primes dividing $v$ outside $240K$ by CRT; primes in the modulus already cannot divide both coefficients. The resulting $r$ is comparable to $r_n$. The scaled errors $p_n-\gamma r_n>0$ and $p_{n-1}-\gamma r_{n-1}<0$ now add in absolute value, with the latter of order $1/r_n$. This gives both bounds in (3). By [Roth's theorem](https://doi.org/10.1112/S0025579300000644), $r_{n+1}=r_n^{1+o(1)}$ in the logarithmic sense (use the usual convergent upper approximation and Roth's lower bound). Thus denominators on the selected parity still have logarithmic ratio tending to one and some $r$ satisfy (3) with $r=Y^{\beta+o(1)}$. This use of Roth makes the threshold non-effective.

In particular $p^3-5r^3\asymp r$, and $c\asymp r$ is coprime to $5r$. Choose $t$ in an interval of size $\asymp Y^{1/3}$ giving $D\in[0.6,0.8]Y^{2/3}$ from (2). The constants implicit in the interval are uniform in the chosen approximants.

## 2. Lift the same divisor phase through the bank

The single congruence
\[
 t^2(p^3-5r^3)\equiv 660r-c\bmod(576Kr)
 \tag{4}
\]
makes (2) integral and $D\equiv220\bmod192K$. Its odd-prime factors all divide $r$. Mod each such prime the coefficient is $p^3$ and the right-hand side is $p$, so there is a unique lift of the unit root $t\equiv p^{-1}$ at each odd prime power. At 2, $v_2(r)=3$ and the modulus in (4) has 2-part 512. The ratio in the square equation is $1\bmod8$. More precisely $(tp)^2\equiv9\bmod16$, since $660r-c\equiv p+8\bmod16$ and $p=1\bmod8$. Choose the sign of the root with $q=ct\equiv5\bmod8$. At every odd bank prime $q\equiv-1$ by the chosen root. This is one unit progression for $t$ of modulus $Q=576Kr$. Note $(c,Q)=1$ by (3). Choose $(t,c)=1$ as well. Ordinary Möbius inversion over $d\mid c$ in this progression gives
\[
 \#t=\frac{|I|}{Q}\frac{\varphi(c)}c+O(2^{\omega(c)})
      \ \ge\ Y^{1/3-\beta-o(1)} .
\]
Neither primality nor squarefreeness is needed. In (1), this yields integral $b=q(q^2-1)/(3a)$ because $D=40a^2+25qa+5q^2+b$ and the other terms are integers.

## 3. Primitive positive witnesses and an actual count

Let $F=20a^2+16qa+4q^2+b$ and $S_0=(q m_0+F)/2$, where $m_0=1704860323$ represents the center congruences. The same check as the positive construction yields $S_0\equiv1\bmod4$ and a nonzero residue mod each odd prime of $12K$. The sum-of-two-squares condition for the center is exactly
\[
 x^2+z^2\equiv S_0\bmod12Kq.
\]
The right-hand side is **also a unit modulo $q$**: modulo $c$ it equals $10a^2$, a unit as $(c,10rt)=1$; modulo $t$ its double is $b\equiv c/(3r)$, also a unit. Here $b=-c(t^2c^2-1)/(3r)$ and $(t,3r)=1$ explains the latter formula. This is why the negative lift need not force both radii to share factors of $q$.

Put $H=\sqrt{qY}$ and use the same physical rectangles $x/H\in[.45,.50]$, $z/H\in[.55,.60]$. Fix a local pair mod $12K$ with opposite parity. For the unit conic mod the odd integer $q$, the number of pairs is $\prod_{p_0^e\parallel q}p_0^{e-1}(p_0-\chi_{p_0}(-1))=q^{1+o(1)}$ by nonsingular lifts. Since $H\gg q$, there are $Y^{1-o(1)}$ actual pairs satisfying the center. To make them coprime, finite additional prime screens cost a positive factor. For a larger prime $s$ dividing both, $s\nmid12Kq$ and $x=sX,z=sZ$. If $s\le H/q$, the same conic count bounds these pairs by $O(H^2\#\text{conic}/(s^2q^2))$, so the summed tail above a fixed cutoff costs an arbitrarily small fraction. For $s>H/q$, each $X$ has at most $O(2^{\omega(q)}\sqrt q)$ possible $Z$ in its interval of length $O(q)$, by the elementary square-root bound modulo each prime power. The total is $O(H q^{1/2+o(1)}\log Y)=Y^{5/6+\beta+o(1)}=o(Y^{1-o(1)})$ with a fixed power saving because $\beta<1/6$. Opposite parity and the coprime radii now certify primitive witnesses.

Since $a,q=o(Y)$ and $F=O(q^2)$, the actual center from $m=(2(x^2+z^2)-F)/q$ is in $[Y,2Y]$. The four paired slots and the singleton are positive and distinct by the separated radii; their diameter has the stated order. For each $t$, a fixed $m$ corresponds to one sum of two squares, with only $Y^{o(1)}$ pairs by the quadratic divisor bound. Different $t$ have distinct $D$ by (2), and the usual bank bands separate distinct $m$. Consequently the $t$ count times the per-$t$ count gives the claimed exponent. All counts concern exact sums, not merely residues or Pell-like admissibility.

## Dictionary and archive checks

The mirror edges of the marked transitive tournament carry the negative offset center and two radii, while its singleton carries the growing sum deficit. The replacement $\ell=5k-q$ reveals a cubic norm-like boundary invariant, and two adjacent convergent vectors repair its modular mark without destroying the real approximation. Forgetting the marks to ordinary A000568 loses both the sign of that center and the exact divisor gate. Riemann's thin Pell band and Euler/Parmenides' endpoint echo were inspiration for putting the real thin strip and arithmetic dependency on the same variables, not an adoption of an Erdős problem.

- [May 2-adic column-family framework](https://github.com/eliottcassidy2000/math/commit/89580156076d1ee3333b646108f33fcd2daa8f8d): a legal move and its preserved two-adic label are separate. Here the sign at 2 has to be selected even after the odd congruences lift.
- [Summer cubic discriminant line audit](https://github.com/eliottcassidy2000/math/commit/5f038660851946647afee993fb3fea850cc80b7d): changing coordinates can reveal one invariant rather than three unrelated cubics. The translation by $5k$ reveals (1), without transferring a Keller statement.
- [October degree-preserving census pre-registration](https://github.com/eliottcassidy2000/math/commit/593105aeddc5855b4740100ff2412eb9eda4e6fd): preserve the correct conditional size while comparing supports. Here a large $q$ does not count until the same bank residue and unit norm fibre both survive.

### Exact replay

The approximate convergents are just sample generation; the displayed inequalities, congruences, positivity and exact tetrahedral sums of the resulting witnesses are checked with BigInt. Probable-prime filtering is only to simplify finding sample square roots, not an assumption in the proof.

~~~js
const K=49n*121n*19n*23n*47n,A=24n*K,M=10n*A,mod=(x,p)=>(x%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function inv(a,b){let x=1n,y=0n,t=b;while(t){const q=a/t;[a,t]=[t,a%t];[x,y]=[y,x-q*y];}if(a!==1n)throw Error('inverse');return mod(x,b);}
function crt(ps,rs){let x=0n,m=1n;for(let i=0;i<ps.length;i++){const p=ps[i];x+=m*mod((rs[i]-x)*inv(m,p),p);m*=p;}return [x,m];}
const [m0,M0]=crt([24n,K],[19n,89n]);
const K1=12n*K;
function pow(b,n,p){let r=1n;b=mod(b,p);while(n){if(n&1n)r=r*b%p;b=b*b%p;n>>=1n;}return r;}
function testPrime(p){
 for(const b of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n]){
  if(p%b===0n)return false;
  let u=p-1n,e=0;while(!(u&1n)){u>>=1n;e++;}
  let w=pow(b,u,p);if(w===1n||w===p-1n)continue;
  for(let i=1;i<e&&w!==p-1n;i++)w=w*w%p;
  if(w!==p-1n)return false;
 }return true;
}
function qr(a,p){a=mod(a,p);let x=pow(a,(p+1n)/4n,p);return x*x%p===a?x:null;}
function sqrt(x){let u=0n,v=1n;while(v*v<=x)v*=2n;while(v-u>1n){let w=(v+u)/2n;if(w*w<=x)u=w;else v=w;}return u;}
const T=x=>(x**3n-x)/6n,ok=(x,s)=>{if(!x)throw Error(s)};
const local=[4n,3n,49n,121n,19n,23n,47n];
function findRez(S){
 const u=[],v=[];
 for(const p of local){
  let pair=null;
  for(let x=0n;x<p&&!pair;x++)for(let y=0n;y<p;y++)if(mod(x*x+y*y-S,p)===0n&&(p!==4n||((x&1n)&&!(y&1n)))){pair=[x,y];break;}
  if(!pair)throw Error("local norm pair");u.push(pair[0]);v.push(pair[1]);
 }return [crt(local,u)[0],crt(local,v)[0]];
}
function cubert(n){let a=0n,b=1n;while(b**3n<=n)b*=2n;while(b-a>1n){const t=(a+b)/2n;if(t**3n<=n)a=t;else b=t;}return a;}
const scale=10n**100n;
let U=cubert(5n*scale**3n),V=scale,p0=0n,r0=1n,p1=1n,r1=0n, approximants=[];
for(let j=0;j<18;j++){
 const a=U/V;[U,V]=[V,U%V];
 const pn=a*p1+p0,rn=a*r1+r0;
 if(j>=5&&pn**3n>5n*rn**3n){
  const det=pn*r1-p1*rn;
  let v=mod((pn*A-rn)*det,M)-M,u=mod((r1-p1*A)*det,M);
  while(u<=2n*(-v)||gcd(u,v)!==1n)u+=M;
  const p=u*pn+v*p1,r=u*rn+v*r1, c=5n*r-p;
  ok(p**3n>5n*r**3n&&c>0n&&gcd(p,r)===1n&&mod(p-1n,M)===0n&&mod(r-A,M)===0n,"approximation");
  approximants.push({p,r,c});
 }
 [p0,p1]=[p1,pn];[r0,r1]=[r1,rn];
}
function phase(p,r,c){
 const J=p**3n-5n*r**3n,N=660n*r-c,Q=576n*K*r;
 let m=r/8n,z=inv(p,m);
 for(const ell of [3n,3n,7n,7n,11n,11n,19n,23n,47n]){
  let h=0n;while(mod((z+h*m)**2n*J-N,m*ell)!==0n)h++;
  z+=m*h;m*=ell;
 }
 let v=0n;while(v<512n&&(mod(v*v*J-N,512n)!==0n||mod(v*c,8n)!==5n))v++;
 const [b,B]=crt([512n,m],[v,z]);
 ok(B===Q&&v<512n&&gcd(b,Q)===1n,"phase");
 return [b,Q];
}
let checks=0,tones=0;
for(const {p,r,c} of approximants.slice(0,4)){
 const [t0,Q]=phase(p,r,c);
 let used=0;
 for(let j=10n**8n;j<10n**8n+4000n&&used<2;j++){
  const t=t0+j*Q;
  if(gcd(t,c)!==1n||!testPrime(t))continue;
  const q=c*t,a=-r*t,D=(t*t*(p**3n-5n*r**3n)+c)/(3n*r),b=q*(q*q-1n)/(3n*a);
  ok(q*(q*q-1n)%(3n*a)===0n&&D===40n*a*a+25n*q*a+5n*q*q+b&&mod(D-220n,192n*K)===0n,"D");
  const F=20n*a*a+16n*q*a+4n*q*q+b,S0=(q*m0+F)/2n;
  ok(mod(S0-10n*a*a,c)===0n&&mod(S0,4n)===1n,"unit norm");
  const Zmod=K1*t*c;
  const [x0,z0]=findRez(S0);
  let x1=1n,z1;for(;;x1++){z1=qr(S0-x1*x1,t);if(z1!==null)break;}
  const Xb=crt([K1,t,c],[x0,x1,a])[0],Zb=crt([K1,t,c],[z0,z1,3n*a])[0];
  const U=sqrt(10n*D/7n),Y=U**3n,H=sqrt(q*Y);
  for(let i=0n;i<8n;i++)for(let j=0n;j<8n;j++){
   let X=45n*H/100n+i*Zmod,Z=56n*H/100n+j*Zmod;
   X+=mod(Xb-X,Zmod);Z+=mod(Zb-Z,Zmod);
   if(gcd(X,Z)!==1n)continue;
   const x=X,z=Z,numer=2n*(x*x+z*z)-F,m=numer/q;
   const r0=[a+x,a-x,a+z,a-z,-4n*a-q],n=r0.map(x=>x+m);
   ok(numer%q===0n&&m>=Y&&m<=2n*Y&&mod(m-19n,24n)===0n&&mod(m-89n,K)===0n&&2n*D>=U*U&&D<=U*U,"bank");
   ok(n.every(x=>x>0n)&&new Set(n).size===5&&n.reduce((s,x)=>s+T(x),0n)===5n*T(m)+m*D/2n,"exact positive");
   ok(r0.slice(1).reduce((s,x)=>gcd(s,x-r0[0]),0n)===1n,"primitive");
   checks++;
  }
  used++;tones++;
 }
}
ok(tones===8&&checks>200,"replay coverage");
console.log({tones,checks});
~~~
