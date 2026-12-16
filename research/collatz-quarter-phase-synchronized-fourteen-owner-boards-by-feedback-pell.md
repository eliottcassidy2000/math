# Simultaneous 14-owner quarter-phase boards on the original rails

**Both original rails have optimal 14-distinct-product banks at infinitely many *common* parameters T.** Keep the thirteen center phases and the phase-5546 literal offsets from the [growing-class feedback construction](https://github.com/eliottcassidy2000/math/blob/0c31f132daee2a45698ecafefac0e75331abfc2c/research/weil-collatz-quarter-phase-growing-squarefree-factor-feedback.md). The previous feedback maps were disjoint mod 71². We normalize two different feedback maps to share a seed and decouple the integral factor scaling from the feedback coefficient. Their parameter curves then meet on an indefinite Pell conic. This is not a Collatz descent claim.

## Feedback with a shared integral seed

On each rail the exceptional product is P(T)=AT²+BT+C with
```
A = 111167234113536;
plus:  B=59962819584, C=6814592,     seed factor a=10561427;
minus: B=28563053568, C=1703846,     seed factor a=10574617.
```
In both cases a divides P(1). The raw read uses respectively literal offsets −222 and −650 in phase 5546, in the convention 4P=5546 N+offset. Set L=Ca, t=Ln, and choose
```
T = t + P(t)/C = 1 + b n + c n²,
b = a(C+B),       c = ACa².
F = a P(t)/C,
G = (C + P′(t) + A P(t)/C)/a.
```
Taylor expansion gives P(T)=FG exactly. T,F,G are integer polynomials in n: all nonconstant coefficients have their denominators cleared by L, and the constant terms are 1,a,P(1)/a, respectively. Thus the two feedback maps share T=1 at n=0 without requiring the same feedback coefficient or the same factor scaling. Their leading ratios are F/T→a and G/T→A/a. Both ratios are strictly below 2124·6144, the side-to-T limit of the original squares. Hence both factors fit for all sufficiently large n.

## Keep the same T on both rails

Use subscripts + and − on b,c and n. The equality of the two T polynomials is equivalent to
```
X² − D Y² = c_-² b_+² − D b_-²,
X = c_- (2c_+ n_+ + b_+),      Y = 2c_- n_- + b_-,
D = c_+ c_-.
```
The seed (X,Y)=(c_- b_+, b_-) is a positive integral point. D is not a square: its square class is C_+ C_-, with C_+=2^7·53239 and C_-=2·269·3167, and 269 has odd valuation in the product. Take a positive Pell unit u+v√D of norm one and raise it to a power whose integer multiplication matrix is the identity modulo 2c_+ c_-. Such a power exists in the finite group of invertible matrices modulo that modulus. Multiply the seed repeatedly by this unit. The norm stays fixed and both congruences recover integral n_+, n_-. They both tend to positive infinity, so the same unbounded integers T work on both original rails. The square classes of the products are **not being fixed**: the Pell equation is on the feedback parameters, not on either exceptional product. In particular the construction is compatible with the [finite square-class obstruction](https://github.com/eliottcassidy2000/math/blob/f7367126f1791e2423dbfbb77daaa6d9cbea0f6f/research/collatz-quarter-phase-no-synchronized-fixed-square-class-rails.md), which implies these simultaneous solutions cannot stay in finite menus of exceptional-product square classes on both rails.

## Exact readout replay

The thirteen center phases are unchanged. With v=6144T+1 and U=2124v+k, a center product at phase s splits as (sv/4)U. These factors fit the original side max(U,2124(v+1)); the largest center phase is 8064, below 4·2124. The exceptional product uses F and G above. The side squared divided by order number 8 tends to 144, strictly below the old cap 145; all other scale constraints and rail residues are those of the original construction. All 14 products have distinct phase coefficients. The replay computes the eventual *literal* parity word on all 20 orders, including quotient ties, and sees minimum distance three.

```js
const l=2124n,v0=6144n,y=5546n,A=y*l*v0*v0/4n,lim=l*v0;
const types=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const phases=[2624n,7544n,7708n,5704n,5828n,7316n,3612n,6192n,7224n,8064n,7488n,6136n,7176n,y];
const rows=[[2791n,-222n,10561427n,297n],[ -895n,-650n,10574617n,1227n]];
const mod=(x,m)=>(x%m+m)%m;
const coeff=[];
for(const [k,off,a,r] of rows){
 const B=y*v0*(2n*l+k)/4n, C=(y*(l+k)+off)/4n, L=C*a;
 const P=t=>A*t*t+B*t+C;
 if(P(1n)%a||a>=lim||A>=a*lim)throw Error("seed or limiting factor");
 const b=a*(C+B),c=A*C*a*a;
 coeff.push([b,c,C]);
 for(const n of [0n,1n,123n]){
   const t=L*n,T=t+P(t)/C,F=a*P(t)/C;
   const top=C+2n*A*t+B+A*(P(t)/C);
   if(P(t)%C||top%a||T!==1n+b*n+c*n*n||F* (top/a)!==P(T))
     throw Error("feedback factorization");
 }
 const D=types.map(x=>mod(x*(k+l)-4n*r,6144n));
 const words=Array.from({length:20},(_,i)=>phases.map(s=>{
   const q=types[i%10],j=s/q,hit=i>=10?48n:0n,e=s===y?off:0n;
   return Number((j-BigInt(s%q===0n&&e+j*(D[i%10]-hit)<0n))&1n);
 }));
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
   if(words[i].reduce((v,x,k)=>v+(x^words[j][k]),0)<3)throw Error("raw distance");
 if(new Set(phases).size!==14||4n*l!==144n*types[8])throw Error("cap or owners");
}
const [[bp,cp,Cp],[bm,cm,Cm]]=coeff, D=cp*cm, X=cm*bp, Y=bm;
if(Cp!==128n*53239n||Cm!==2n*269n*3167n||Cp%269n===0n||Cm%(269n*269n)===0n)
 throw Error("Pell discriminant");
if(X*X-D*Y*Y!==cm*cm*bp*bp-D*bm*bm||mod(X-cm*bp,2n*cp*cm)||mod(Y-bm,2n*cm))
 throw Error("common seed");
console.log("both raw banks and the synchronized Pell seed verified");
```

The [full-square lower bound on the original T=1 boards](https://github.com/eliottcassidy2000/math/blob/faa7e9c829414661b21b1ff24b139736a4b915c6/research/ramanujan_collatz_quarter_phase_fourteen_distinct_product_owners.md) is separate. The construction here establishes simultaneous 14-owner feasibility, not a new lower bound for unrestricted crops at the large synchronized parameters.
