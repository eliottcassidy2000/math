# One +2 tournament switch carries higher addresses at every prime below 100

**PROVED with an exact finite phase certificate.** Extend
[Kaczynski's joint 2/3/5/7 branch](kaczynski_chan_pak_joint_2357_prime_address_20261211.md)
in the same ten-vertex seed, using only heads empty or BB and a tail
A^r B^s. For every sufficiently large fixed tournament order, there
is a common noncritical branch for **all 25 primes below 100**.
No arbitrary head, arbitrary low residues, or improvement in the real
height approximation is asserted. The common step is large:
L=19,709,529,840. This is a finite address theorem, not a practical
small-order construction or absolute Chan–Pak placement.

Choose branch r=r_0+Lj, s=s_0−Lj, with r+s fixed. On its surviving
p-adic count F_p, the exact difference law is

    v_p(F_p(j)-F_p(j')) = nu_p + v_p(j-j'),

where nu_2=8, nu_3=3, nu_p=2 at p=5,7,11,13,23,29,41, and nu_p=1
at the other sixteen primes. Hence for target depths d_p>=nu_p,
a block of prod_p p^(d_p−nu_p) consecutive j slots suffices to choose
all higher lifts simultaneously. The freely chosen digits start above
the branch's fixed lower residues. For the actual integer count,
require both runs at least D=max_p d_p to kill nonunit bases.
For example, with n=N−10 and head w, the conservative explicit
condition n−|w|−2D+1 >= L prod_p p^(d_p−nu_p) provides enough slots.
The literal arc preserves the exact +2 gap. Since the permitted head
is chosen by n's parity (empty if even, BB otherwise), the limiting real
heights along long runs remain the previous 5664 and 2301 after
division by 4^n.

## A finite phase test and why it lifts

The 36 labelled-bin monomials of the inherited lower-board reader have
at most four bins. Conditioning on which bins are hit by the A-run and
then the B-run, inclusion–exclusion writes the count on w A^r B^s
as an integer linear combination of a^r b^s for 0<=a,b<=4. At prime p
discard terms with nonunit a or b, valid modulo p^d for r,s>=d.
For p>=5 let lambda_p be lcm(ord_p(2),ord_p(3)); it also kills all
orders of bases 1,2,3,4. For p=2,3 use lambda_p=12. The local
step is r+=lambda_p, s-=lambda_p. The resulting j-bases are
(a/b)^lambda_p in 1+p^t Z_p, with t>=4,2,1 for p=2,3,>=5 respectively.

The inherited difference-quotient estimate (also directly by expanding
exp(j log U)) implies it equals the first step difference modulo
p^(2t-v_p(2)). For the local steps require exact valuations
e_p=6,2,1 respectively, below this error threshold. Thus a single
step test proves the isometry at all depths. These step tests are
periodic in r,s modulo lambda_p: the base powers need only be known
modulo p^(e_p+1−t), which is 8 at 2, 3 at 3 and p at larger primes.
The periods of the unit bases at those precisions divide lambda_p.
The replay calculates the actual differences modulo p^(e_p+1) with
baseline 5 lambda_p on both sides, so all nonunits have been killed.

After combining the phases and replacing the step by L, the
valuation is nu_p=e_p+v_p(L/lambda_p); no new derivative test is
needed. The local law supplies an injective map at each depth between
the finite input slots modulo p^(d_p−nu_p) and one output coset of
the same size, hence the map is onto that coset. The input moduli
are coprime, giving exactly the claimed joint address by CRT.

## A different CRT: complete the phase *before* choosing the digits

The elementary distinction is between selecting output digits within a
chosen lane and finding a lane satisfying simultaneous **tame phase**
constraints. They use CRT at different stages. Here one need not scan
19,709,529,840 total orders:

1. First combine all primes whose lambda_p divides L_0=55,440.
   These are 20 of the 25 primes. With the indicated head, for every
   n mod L_0 some r phase in 0..37 passes all their tests
   (s=n−|w|−r). The largest first-success r phase is exactly 37.
2. For a new block of primes with period m and g=gcd(m,L_old),
   the already chosen r fixes just its class mod g. For each head, each
   total r+s mod m, and each prescribed r mod g, check whether a
   representative r mod m passes the whole block. If even the minimum
   count is positive, a generalized CRT lift cannot spoil earlier tests.
3. The complete local lift certificates are:

   | Appended block | m | g | Minimum completions |
   |---|---:|---:|---:|
   | {47} | 23 | 1 | 21 |
   | {53,79} | 156 | 12 | 9 |
   | {59} | 58 | 2 | 25 |
   | {83} | 82 | 2 | 38 |

The coupled {53,79} block is essential to this *proof procedure*:
both use the same new factor 13, so one cannot claim that their
separate completions are independent. The output digit CRT only
comes after this stage. None of this implies that adding arbitrary
new primes always works. There is no contradiction with output pins
that force a fold on a different alternating ladder, or with a
request to choose the lower residues on this very family.

## Archive and replay

[Session 200's synchronized source-lift proof](../../session200/height-bounded-source-lifting/PROOF.md)
kept the shared congruence phase rather than multiplying independent
readouts. That transfers here to the overlap g, not to a claim that all
phases are hit. [Mahler's original interpolation paper, pp. 600–601
of the reprint](https://content.ems.press/assets/public/full-texts/books/252/chapters/online-pdf/252-chapter-4989.pdf#page=2)
explicitly distinguishes p-adic interpolation/derivation from an ordinary
mean-value argument; this is why the certificate uses the uniform
difference quotient, not numerical derivatives. The analytic estimate
above is the one for the finite exponential family, not a consequence
of differentiability alone.

The standalone replay uses the published 36 coefficients but recomputes
the labelled-bin transitions and all modular differences. It checks
55,440 base order phases and the four complete local lifting tables.

```js
console.log((()=>{
function aut(poly,mod){let ns=0,st=[],ends=[],starts=[];for(const [tex,coef] of Object.entries(poly)){if(coef%mod===0)continue;let len=tex.length,rad=[...tex].map(c=>c==="Q"||c==="R"?3:2),n=rad.reduce((p,r)=>p*r,1),w=rad.map((r,i)=>rad.slice(0,i).reduce((p,v)=>p*v,1));
starts.push(ns);
for(let i=0;i<n;i++){let d=rad.map((r,j)=>Math.floor(i/w[j])%r);ends.push(d.every((v,j)=>v===rad[j]-1)?coef%mod:0);let tr=[[new Map(),new Map()]];let ss=[new Map(),new Map()];for(let a=0;a<2;a++)for(let j=0;j<len;j++){if(!d[j]&&a===0&&(tex[j]==="P"||tex[j]==="R"))continue;let dd=(rad[j]===2||a===1)?1:2;let u=i+ns+(dd-d[j])*w[j];ss[a].set(u,(ss[a].get(u)??0)+1);}st.push(ss);}ns+=n;}
return {ns,st,ends,starts,mod};}
function mul(M,v,a){const x=new Array(M.ns).fill(0);for(let j=0;j<M.ns;j++)if(v[j])for(const [i,k] of M.st[j][a])x[i]=(x[i]+v[j]*k)%M.mod;return x;}
function dual(M,v,a){return M.st.map(s=>{let x=0;for(const [i,k] of s[a])x+=v[i]*k;return x%M.mod;});}
function init(M){let x=new Array(M.ns).fill(0);for(let i of M.starts)x[i]=1;return x;}
function rd(u,v,M){let s=0;for(let i=0;i<u.length;i++)s+=u[i]*v[i];return s%M.mod;}
function word(M,s){let v=init(M);for(let c of s)v=mul(M,v,c==="A"?1:0);return rd(v,M.ends,M);}

const pp={"R":1060,"RV":2328,"PR":772,"PRV":1396,"RVV":1580,"PRVV":624,"P":4590,"PV":8574,"PP":1224,"PPV":1800,"PVV":4560,"PPVV":576,"":3129,"V":6551,"VV":4190,"Q":2358,"QV":3557,"PQ":4225,"PQV":5580,"PPQ":1396,"PPQV":1248,"QR":308,"QRV":434,"PQR":258,"PQRV":256,"RVVV":312,"PVVV":576,"VVV":768,"QVV":1256,"PQVV":1560,"QRVV":128,"QQ":226,"QQV":176,"PQQ":434,"PQQV":256,"PPQQ":128};
const specs=[[2,12,6],[3,12,2],[5,4,1],[7,6,1],[11,10,1],[13,12,1],[17,16,1],[19,18,1],[23,11,1],[29,28,1],[31,30,1],[37,36,1],[41,40,1],[43,42,1],[47,23,1],[53,52,1],[59,58,1],[61,60,1],[67,66,1],[71,35,1],[73,36,1],[79,78,1],[83,82,1],[89,88,1],[97,48,1]];
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const mm=(x,m)=>(x%m+m)%m;
const C=specs.map(([p,l,e])=>{
 const M=aut(pp,p**(e+1)),D=5*l,V=[M.ends];
 for(let i=1;i<=D+l;i++)V.push(dual(M,V[i-1],0));
 return ["","BB"].map(h=>{const U=[Array.from(h).reduce(v=>mul(M,v,0),init(M))];for(let i=1;i<=D+2*l;i++)U.push(mul(M,U[i-1],1));
  const t=new Uint8Array(l*l);for(let u=0;u<l;u++)for(let v=0;v<l;v++){const delta=rd(U[D+u+l],V[D+v-l],M)-rd(U[D+u],V[D+v],M);t[u*l+v]=delta%(p**e)===0&&delta%(p**(e+1))!==0;}return t;});
});
const ids=specs.map((_,i)=>i), ps=group=>group.map(p=>specs.findIndex(q=>q[0]===p));
const L0=55440;
const good=(i,h,n,u)=>{const l=specs[i][1];return C[i][h][mm(u,l)*l+mm(n-u,l)];};
const base=ids.filter(i=>L0%specs[i][1]===0);
let max=-1;
for(let n=0;n<L0;n++){const h=n%2;let u;for(u=0;u<=37;u++)if(base.every(i=>good(i,h,n-2*h,u)))break;
 if(u>37)throw Error("base coverage "+n);max=Math.max(max,u);}
if(max!==37)throw Error("base maximum");
let L=L0,blocks=[];
for(const group of [[47],[53,79],[59],[83]]){
 const ii=ps(group),m=ii.reduce((v,i)=>lcm(v,specs[i][1]),1),g=gcd(L,m);
 let min=Infinity;
 for(let h=0;h<2;h++)for(let n=0;n<m;n++)for(let r=0;r<g;r++){
  let c=0;for(let u=r;u<m;u+=g)if(ii.every(i=>good(i,h,n,u)))c++;
  min=Math.min(min,c);
 }
 if(!min)throw Error("missing completion");
 L=lcm(L,m);blocks.push([group,m,g,min]);
}
const vp=(n,p)=>n%p===0?1+vp(n/p,p):0;
return {max,blocks,L,offsets:specs.map(([p,l,e])=>[p,e+vp(L/l,p)])};
})());
```
