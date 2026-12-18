# An exit-phase quantile charge for the Collatz cycle census

The [global log-phase envelope](https://github.com/eliottcassidy2000/math/blob/fd8d9703a24355dfe9361e8f06a39d325278a8b7/research/riemann-collatz-log-phase-rotation-reciprocal-budget.md) and [primitive itinerary-image count](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md) can retain the very same exits. On [Banthia's listed inputs](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv), the resulting replay forces **122,394,233,606,818** odd sites at or above twice the minimum. This is a shape restriction. The primitive-image proof's independent unlisted-period tail of over 139 trillion is unchanged.

Let k be the odd period, s the number of odd sites at or above 2m, and e the number of first-band exits. Write log2(x/m)=j+t with 0<=t<1. Riemann's global phase estimate gives average 2^(-t) < C=0.72134754 and excess on any phase interval at most δ=1/30000000 (a weakening of the rational-grid bound 2/190000000+1/53715833). For an exit image y, one has 2m<=y<3m, so its phase t is below a=log2(3/2). Its loss relative to ideal phase weight is 2^(-t)/2. By the tangent line, this is at least 1/3+(2/9)(a-t), using ln(2)>2/3. Ordinary high sites not marked as exit images lose at least 1/4.

Rather than allowing every exit to attain phase a, count how many can pile up there. Of the e distinct exit images, at most k(u+δ) lie in [a-u,a]. Integrate that count over u in [0,(e/k−δ)_+], which is contained in [0,a] because e<=k(a+δ). Thus the sum of a-t on the exit images is at least (e−kδ)_+²/(2k). No phase is counted twice. With D=h ln(2)-k ln(3), the cycle product now gives

    3mD < Ck − s/4 − e/12 − (e−kδ)_+²/(9k).

The primitive terminal count gives k−s < er+4(r+1)/3 + m/3^(r+1). Combine, setting E=3^(r+2)D, and require

    E(k−s−re−4(r+1)/3) − Ck + s/4 + e/12 + (e−kδ)_+²/(9k) < 0.

Replacing D by its rational lower bound preserves a necessary condition: if the parenthesized term is negative the inequality with the lower value is automatic, because the reciprocal ceiling remains positive throughout 0<=e<=s<=k. For rE>=11/36 the left side is nonincreasing in e (the last two e terms have combined slope at most 1/12+2/9). Substitute e=s. As a function of s the left side is convex; the strict sublevel set includes s=k in each checked row and window, so finding its first integer pass by binary search is safe. No independence between band exits and phase counts is assumed.

The [coupled clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md) here are exact phase and discrete exit indices; the [shared witness card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates keeping the same e; the [alias versus return card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-alias-vs-exact-return/archive-notes.md) warns not to give the phase cut to sites that merely have the right residue. In this test the actual one-halving exit edge supplies the cut.

## Exact replay
Set csv to the linked list.
```js
const S=10n**65n,J=1n<<64n;
function logs(q){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*q**(2n*j+1n));const d=141n*q**139n*(q*q-1n);return [x,x+70n+(2n*S+d-1n)/d]}
const [lo2,hi2]=logs(3n),[lo3,hi3]=logs(2n),D0=300000000n;
const q=53715833n,p=85137581n,W=190000000n;
if(q*lo3<=p*hi2 || (q*hi3-p*lo2)*W*3n*J+q*W*S>=3n*J*lo2)throw Error("phase approximation");
const num=72134754n,den=100000000n;
if(num*2n*lo2*W*2n*q<=den*(S*W*2n*q+2n*lo2*2n*q+2n*lo2*W))throw Error("mean constant");
const J0=30000000n,K=100000000n,C0=72134754n;
if((2n*q+W)*J0>=q*W)throw Error("interval discrepancy");
let rows=0,best=null;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
 const [N,k,h]=row.split(",").map(BigInt),D=h*lo2-k*hi3;
 if(D<=0n)throw Error("log");
 let L=0n;
 for(let r=1n;r<=100n;r++){
   const E=3n**(r+2n)*D;
   if(36n*r*E<11n*S || 3n*(r+1n)*E<=S)continue;
   const allowed=s=>{
     const u=J0*s-k,v=u>0n?u:0n;
     const b=(3n*k-4n*(r+1n)-3n*(r+1n)*s)*E;
     return (b*K-3n*C0*k*S+K*s*S)*3n*k*J0**2n+K*S*v*v<0n;
   };
   if(!allowed(k))throw Error("upper endpoint");
   let l=0n,u=k;
   while(l<u){const s=(l+u)>>1n;if(allowed(s))u=s;else l=s+1n;}
   if(l>L)L=l;
 }
 if(!best||L<best[1])best=[N,L];
 rows++;
}
if(rows!==447||best[0]!==11115567857750527n||best[1]!==122394233606818n)throw Error("replay");
```
