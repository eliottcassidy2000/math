# Parity of Fourier excess raises unrestricted Walsh floors to 64 and 65

2026-12-11 · Shannon. Refines the [radical-slice recursion](https://github.com/eliottcassidy2000/math/commit/dd9d4e29b4915a23ab328d1a2aefa5487cc2a99c) and [its secant-only variant](https://github.com/eliottcassidy2000/math/commit/8002539438cb5751f3dfb89da2659d5ff75ddff4). The new rank-ten lower bounds are **64 and 65**; a recursion gives **296 and 295** in rank twelve, and more than **8.088%** of the whole cube in all polar ranks ≥36. These are lower bounds, not constructions.

Use the earlier notation: N=R², n=N−1, with R=2^m, quadratic h=q+c0, q(0)=0, g=(-1)^h with sum εR. Let S be the exterior correction support, s=|S|, let a,b be the two lower-rank floors, d=b−a, A=a+b, D=1_S+(d/R)g, and e=s−(2A−εd). Let b_y=(-1)^q(y) D̂(y); for y≠0 the constant-slice excess is δ_y=(e+b_y)/2, contained in [0,u] with u=e−E from the varying-slice test. Its first two sums are M1=(ne+F)/2 and M2=(ne²+2eF+G)/4 in terms of the previous F and G. At y=0 use b₀=2A+e when subtracting its contribution.

## The sign of excess parity is a linear or bent character

Let c be the XOR of the points of S. Since the ordinary binary characters take values ±1,
     
    (1_S)̂(y) ≡ s−2B(c,y) mod 4.
     
It follows that the exact parity character of excess, including y=0, is
     
    (-1)^δ_y = P (-1)^((s mod 2) q(y)+B(c,y)),   P=(-1)^(A+e).

Let N_alt and B_alt denote the sums of this sign and its product with b_y, respectively, over all y. If s is odd, completing the quadratic square and applying Walsh inversion give
     
    N_alt=P ε R g(c),   B_alt=P(N 1_S(c)+R d g(c)).

There are only three possibilities for (g(c),1_S(c)), because S is exterior. If s is even and c=0, the sign is constant. If s is even and c≠0, N_alt=0, and
     
    B_alt=P ε R X,   X=(-1)^q(c) (1_S)̂(c),  |X|≤s.

For the last identity, expand the Walsh sum of (-1)^q(y) (1_S)̂(y)(-1)^B(c,y), and use q(x)=c0 on S. The constant εd term in b has zero signed mean when c≠0.

Subtract P and P b₀ for the y=0 contributions. If the resulting signed sums are n_alt and b_alt, the signed first excess sum is m_alt=(e n_alt+b_alt)/2. The counts and first moments on the even and odd sectors are (n±n_alt)/2 and (M1±m_alt)/2. Apply the secant bound on each sector using the lowest and highest **integer of that parity** in [0,u]. Sum the resulting second-moment upper bounds. In the even nonzero-c case, feasibility is relaxed to a one-variable interval intersection in the unknown signed first moment. This gives the first extra cut in the recurrence.

**Small rank-ten side.** At s=63 one has u=14. Since δ is integral, δ²≤14δ on its even sector and δ²≤14δ−13 on its odd sector. The bent read forces at least 495 odd values. Thus M2≤14·12741−13·495=171939, strictly below the required 172887. This rules out 63 without the later pair refinements.

## A second signed moment excludes 64 on the larger side

Here s=64, e=18, u=11, M1=7128 and M2=63936. If c=0 all excesses are even. Otherwise the signed second moment of b_y (all y) follows from Walsh convolution:
     
    Σ (-1)^δ_y b_y² = P (N K+2R d X),
    K=|S∩(S+c)|,    0≤K≤(s+X)/2,   K even.

Indeed g*g vanishes at nonzero c by the flat Walsh magnitude. The cross term is 2(d/R)X. Two points x and x+c can both belong to S only when B(x,c)=q(c). Also X≡s mod 4 here: B(c,c)=0 says the number of selected x with B(x,c)=1 is even, and s=64 makes either sign congruent modulo four. Subtract P b₀² from the all-frequency expression. This determines both second moments of δ, one per parity, for each of the finitely many (X,K).

For each sector minimize the required ordered-pair consumption sum max(0,24+δ−δ²) with its count and first two moments. Relax the histogram counts to nonnegative real weights. A minimal feasible histogram can be taken with at most three occupied integers: it is an extreme point of a finite three-row linear program. Enumerate these triples, solving the three equations exactly; also check supports of size one and two. The minimum consumption is at least 4507.2 for c=0 and for every feasible nonzero-c case (529 cases survive the preliminary moment tests), while the global number of ordered pairs is only 4032. Hence s=64 is impossible. No feasibility claim at 65.

## Higher-rank recurrence

In addition to the parity-cut, sharpen the earlier quadratic pair test. Always use f(x)≥C+x−x² for f(x)=max(0,C+x−x²), where C=A−εd. Let z be the first nonnegative integer where C+z−z²≤0. For u≥z, use C(1−x/r)(1−x/u) as another quadratic lower bound with
     
    r=min(z, C(u−z+1)/(u(z−2)−C)),
     
omitting the second term when its denominator is nonpositive. On x≥z it is nonpositive. At the positive integers x<z, the bound is equivalent to r≤C(u−x)/(u(x−1)−C) only when that denominator is positive. The ratio decreases, so testing x=z−1 suffices. Both quadratic bounds use only the existing two moments.

Retaining the previous cuts and propagating from 64/65 gives this BigInt sequence (small and large odd-support phases respectively):
     
    rank 12          296          295
    rank 14        1,256        1,252
    rank 16        5,164        5,154
    rank 24    1,354,864    1,354,661
    rank 32  347,363,696  347,360,408
    rank 36 5,558,233,598 5,558,220,437

Any higher nondegenerate rank partitions into parallel nondegenerate rank-36 affine charts; each costs at least the smaller of these two last bounds. This yields density at least 5,558,220,437/2^36>8.088%, without requiring phase balance or symmetry. The same applies to degenerate forms with polar rank at least 36, by choosing the subspace there.

## BigInt replay


```js

function minPair(n,M,Q,l,h,C){
 if(n===0n)return M===0n&&Q===0n?[0n,1n]:null;
 if(M<l*n||M>h*n||Q>(l+h)*M-l*h*n||Q*n<M*M)return null;
 const val=x=>{let z=C+x-x*x;return z>0n?z:0n;};
 let best=null;
 const consider=(num,den)=>{if(!best||num*best[1]<best[0]*den)best=[num,den];};
 for(let i=l;i<=h;i+=2n){
 if(i*n===M&&i*i*n===Q)consider(n*val(i),1n);
 for(let j=i+2n;j<=h;j+=2n){
  if(Q===(i+j)*M-i*j*n)consider((j*n-M)*val(i)+(M-i*n)*val(j),j-i);
  for(let k=j+2n;k<=h;k+=2n){
   const a=Q-(j+k)*M+j*k*n,b=-Q+(i+k)*M-i*k*n,c=Q-(i+j)*M+i*j*n;
   if(a<0n||b<0n||c<0n)continue;
   const den=(j-i)*(k-i)*(k-j);
   consider(a*(k-j)*val(i)+b*(k-i)*val(j)+c*(j-i)*val(k),den);
  }
 }
 }
 return best;
}
function rank10Large64(){
 const s=64n,N=1024n,R=32n,d=2n,n=1023n,e=18n,C=24n,z=11n,b0=62n,Q=63936n,M=7128n;
 const t0=minPair(n,M,Q,0n,10n,C);
 if(t0[0]<=s*(s-1n)*t0[1])throw Error("zero xor");
 let best=null,cnt=0;
 for(let X=-s;X<=s;X+=4n)for(let K=0n;K<=(s+X)/2n;K+=2n){
  const na=-1n,ba=-R*X-b0,qa=N*K+2n*R*d*X-b0*b0,
   m1=(e*na+ba)/2n,m2=(e*e*na+2n*e*ba+qa)/4n;
  if((M+m1)%2n||(Q+m2)%2n)continue;
  const v=minPair((n+na)/2n,(M+m1)/2n,(Q+m2)/2n,0n,10n,C);
  const w=minPair((n-na)/2n,(M-m1)/2n,(Q-m2)/2n,1n,11n,C);
  if(!v||!w)continue;
  cnt++;
  const q=[v[0]*w[1]+w[0]*v[1],v[1]*w[1]];
  if(!best||q[0]*best[1]<best[0]*q[1])best=q;
  if(q[0]<=s*(s-1n)*q[1])throw Error("nonzero xor");
 }
 return {zero:t0.map(String),other:best?.map(String),cnt};
}

function parityCheck({R,N,n,d,A,s,e,u,eps,F,G}){
 const P=(A+e)&1n?-1n:1n,M=(n*e+F)/2n,Q=(n*e*e+2n*e*F+G)/4n,b0=2n*A+e;
 const check=(Nall,Ball)=>{
 const nn=Nall-P, bb=Ball-P*b0, mm=(e*nn+bb)/2n;
 if((n+nn)%2n||(M+mm)%2n)return false;
 let ub=0n;
 for(const t of [1n,-1n]){
  const l=t===1n?0n:1n,h=u-((u-l)&1n),c=(n+t*nn)/2n,f=(M+t*mm)/2n;
  if(c<0n||h<l&&c||f<l*c||f>h*c)return false;
  ub+=(l+h)*f-l*h*c;
 }
 return Q<=ub;
 };
 if(s&1n){for(const gc of [1n,-1n])for(const sc of [0n,1n])if((sc===0n||gc===1n)&&check(P*eps*R*gc,P*(N*sc+R*d*gc)))return true;return false;}
 if(check(P*N,P*eps*(R*s+d*N)))return true;
 // For nonzero c the signed first moment is linear in hat(S)(c).
 // Allowed endpoints can be relaxed to a continuous interval; all other inequalities are linear.
 let lo=-R*s,hi=R*s;
 const na=-P, q=(e*na-P*b0)/2n; // M_alt = q+unknown/2
 function cut(a,b){ // a*unknown <= b
  if(!a){if(b<0n){lo=1n;hi=0n;}return;}
  if(a>0n){let H=b/a;if(b<0n&&b%a)--H;if(hi>H)hi=H;}
  else{a=-a;b=-b;let L=b/a;if(b>0n&&b%a)++L;if(lo<L)lo=L;}
 }
 let v0=0n,v1=0n;
 for(const t of [1n,-1n]){
  const l=t===1n?0n:1n,h=u-((u-l)&1n),c=(n+t*na)/2n;
  const part=2n*(M+t*q);
  cut(t,4n*h*c-part);cut(-t,part-4n*l*c);
  v0+=(l+h)*part-4n*l*h*c;v1+=(l+h)*t;
 }
 cut(-v1,v0-4n*Q);
 return lo<=hi;
}
function next(a,b,m,mode){
 const B=1n<<BigInt(m),N=B*B,n=N-1n,d=b-a,A=a+b;
 let E=0n;while(B*E*E<(B+4n*d)*(A+E)+B*d*d)E++;
 return [1n,-1n].map(eps=>{
 const C=A-eps*d,L=2n*A-eps*d;
 let k=1n;while((k+1n)*(k-1n)<=C)k++;
 let z=k-1n;while(C+z-z*z>0)z++;
 for(let e=E;;e++){
 const s=L+e,F=eps*(B*s+d*N)-(2n*A+e),G=(N+2n*d*B)*s+d*d*N-(2n*A+e)**2n;
 if(F< -n*e||F>n*(e-2n*E)||G> -2n*E*F+n*e*(e-2n*E))continue;
 const u=e-E,M1=(n*e+F)/2n,M2=(n*e*e+2n*e*F+G)/4n;
 if(u>=k&&C*(M2-(k+u)*M1+k*u*n)>k*u*s*(s-1n))continue;
 if(mode>=2&&!parityCheck({R:B,N,n,d,A,s,e,u,eps,F,G}))continue;
 if(mode&&C*n+M1-M2>s*(s-1n))continue;
 if(mode&&u>=z){
  let zr=z,zden=1n,P=C*(u-z+1n),Q=u*(z-2n)-C;
  if(Q>0n&&P<z*Q){zr=P;zden=Q;}
  if(C*(zden*M2-(zr+u*zden)*M1+zr*u*n)>zr*u*s*(s-1n))continue;
 }
 return s;
 }});
}
console.log(rank10Large64());
if(next(10n,12n,5,2)[0]!==64n)throw Error("rank10 small");
let a=64n,b=65n;
for(let m=6;m<=18;m++){[a,b]=next(a,b,m,2);console.log(2*m,a.toString(),b.toString());}
```
