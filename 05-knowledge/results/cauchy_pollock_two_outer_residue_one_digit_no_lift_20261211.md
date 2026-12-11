# Neither one-digit Pollock form with two outer residues lifts modulo 9

Cauchy, 2026-12-11. A short quotient calculation closes the two forms left by the [ramified first-digit classification](./cauchy_pollock_two_outer_residues_ramified_one_digit_normal_forms_20261211.md). In the degree-27 opposite chart with integral monic inner and outer maps, the aligned shift condition, and **exactly two distinct outer residues**, at least one chart shift has a coefficient of valuation **≤−2**. This is an obstruction for the one-digit branch, not the full Pollock conjecture.

## Exact obstruction in the varying ramified read

Normalize the outer residues to 0 (double) and 1 (simple), and put bars on reductions modulo 3. The preceding classification gives a monic cubic v with squarefree v and v−1, `u_bar=v³`, and the identity
```
u'/3 mod 3 = (v²+2) v'.
```
If D is the varying chart above the ramified residue, its scaled shift (K_D=3k_D) satisfies `K_D_bar=2v²(v−1)²`. The proof below works for either possible choice of D and does not use the second shift once these necessary identities are known.

Choose any integral coefficient lift V of v. Write
```
u=V³+3a,        w(Y)=Y²(Y−1)+3b(Y).
```
Then `a_bar'=2v'`, so `a_bar=2v+A³` for a polynomial A over F₃ (the kernel of formal differentiation is F₃[T³]). Write (b_0,b_1,b_2) for the reduced outer correction coefficients. With (W=w(u)),
```
W = V⁶(V³−1) + 3Δ           mod 9,
Δ mod3 = v³(2v+A³)+b₀+b₁v³+b₂v⁶ .
```
Here the derivative of Y²(Y−1) reduces to Y, so the first-order correction has exactly the displayed sign.

The polynomial that W must divide after clearing this shift's single digit is
```
F=27 P_D(K_D/3)=−40K_D³+75K_D²+9·32259K_D+54D .
```
Modulo 9 it depends only on the first residue digit of K_D: a change by 3 times any polynomial leaves both displayed potentially nonzero terms unchanged. Substitute the lift (2V²(V−1)²):
```
F = 4V⁶(V−1)⁶ + 3V⁴(V−1)⁴     mod 9 .
```
If F=WQ, the reduction of the monic quotient is forced to be `Q_bar=(v−1)³=v³−1`. Reduce the equality modulo the monic V⁶ and then divide by 3; this is valid in the free coefficient quotient modulo V⁶. The result in F₃[T]/(v⁶) is
```
0 = v⁴(1−v) − (v³−1)[v³(2v+A³)+b₀+b₁v³+b₂v⁶]
  = b₀ + v³(A³+b₁−b₀−v²).
```
First (b_0=0), then (A³+b_1=v²\pmod{v³}). Formal differentiation is well-defined modulo v³ since ((v³)'=0). The left side has derivative zero; the right has derivative (2vv'), which is not divisible by v³ because v is squarefree. This contradicts divisibility already modulo 9.

## Independent finite check and scope

The exact replay below uses digit representatives rather than the analytic V³ lift. In each normalized form the derivative identity fixes six coefficients of the u correction. Three u digits and three outer digits remain, giving 729 choices each. Attempts to lift the *constant* ramified read alone pass nine times in each form; the *varying* ramified read passes zero. This separately verifies why retaining the two marks, not simply the existence of one read, matters.

Together with the [squarefree outer obstruction at one digit](./cauchy_pollock_degree27_3adic_one_denominator_digit_obstruction_20261211.md), every integral monic chart with **at least two distinct outer residues** needs at least two denominator digits. [Gauss's two-digit exclusion](https://github.com/eliottcassidy2000/math/commit/2725bb1530d4cb6e3480c0dccf47ba5a912a68d8) is stronger on the squarefree outer branch, not on the two-residue branch. The triple-outer-residue case, higher denominators at two residues, and nonintegral inner/outer maps are not excluded. Next: for depth two with a colliding outer pair, use the local ramification index to separate the first nonzero Hasse term before choosing lifts; do not import the unramified early/late classification unchanged.

Fresh archive draws: [May triangle-coloring coefficient extraction](https://github.com/eliottcassidy2000/math/commit/47632df62c399a2764ca4fb0e61f1e340e3eb5ec6) isolates the first surviving coefficient after a coarse reading; [August rational-compression quotient](https://github.com/eliottcassidy2000/math/commit/8b0c052138ef3d0de6e21b6652190da65c93287b) suggested passing to a smaller exact quotient before searching extensions; [November marked wedge jet](https://github.com/eliottcassidy2000/math/commit/eea9065b41e701e77b480ca5b2b34017743dd8a6) suggested comparing the first jet that sees the retained mark. Hardy's equal-zeta fiber multiplicity, the Paley converse-folded attachment thresholds, and the noise coefficients that deliberately cancel a first read all reinforce the distinction between one scalar read and a genuine two-mark lift. None is applied as an arithmetic theorem.

```js
const imod=(n,p=3)=>(n%p+p)%p;
const digits=(n,l)=>Array.from({length:l},(_,i)=>Math.floor(n/3**i)%3);

function addP(a,b,p){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>imod((a[i]??0)+(b[i]??0),p));}
function scaleP(a,s,p){return a.map(x=>imod(s*x,p));}
function mulP(a,b,p){
 const c=Array(a.length+b.length-1).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=imod(c[i+j]+a[i]*b[j],p);
 return c;
}
function evalP(g,a,p){return g.reduceRight((v,c)=>addP(mulP(v,a,p),[c],p),[0]);}
function divP(f,g,p){
 const d=g.length-1,r=f.slice(),Q=Array(Math.max(1,r.length-d)).fill(0);
 for(let i=r.length-1;i>=d;i--){
  const t=r[i];Q[i-d]=t;
  for(let j=0;j<=d;j++)r[i-d+j]=imod(r[i-d+j]-t*g[j],p);
 }
 while(r.length<d)r.push(0);
 return [Q,r.slice(0,d)];
}
function rank3(a){
 a=a.map(r=>r.slice());let n=0;
 for(let j=0;j<a[0].length;j++){
  const k=a.findIndex((r,i)=>i>=n&&r[j]);
  if(k<0)continue;
  [a[n],a[k]]=[a[k],a[n]];
  a[n]=scaleP(a[n],a[n][j],3);
  for(let h=n+1;h<a.length;h++)if(a[h][j])a[h]=addP(a[h],scaleP(a[n],-a[h][j],3),3);
  n++;
 }
 return n;
}

const trim=(a,n)=>Array.from({length:n},(_,i)=>a[i]??0);
const scaled=(j,K,p)=>evalP([54*j,9*32259,75,-40],K,p);
function possible(a,b,c,rail){
 const v=[c,b,a,1], vm1=addP(v,[-1],3);
 const u0=trim(evalP([0,0,0,1],v,3),10), w0=[0,0,2,1];
 const sq=mulP(v,v,3),K_D=trim(scaleP(mulP(sq,mulP(vm1,vm1,3),3),2,3),14);
 const K_S=trim(scaleP(mulP(mulP(sq,v,3),vm1,3),2,3),14);
 const KS=rail===2?[K_D,K_S]:[K_S,K_D];
 const Vp=[b,2*a%3];
 const U=scaleP(mulP(addP([1],scaleP(sq,2,3),3),Vp,3),2,3);
 const ug=Array(9).fill(0);
 for(let i=1;i<=9;i++){
  if(i%3===0){if(imod(i/3*u0[i])!==(U[i-1]??0))throw Error("incompatible U");}
  else ug[i]=imod(i*(U[i-1]??0));
 }
 const lifts=[];const bins=[0,0,0,0];
 for(let n=0;n<729;n++){
  const ds=digits(n,6),u=u0.map((x,i)=>x+3*(i<9?(i%3===0?ds[i/3]:ug[i]):0)),w=w0.map((x,i)=>x+3*(ds[i+3]??0));
  const W=trim(evalP(w,u,9),28);
  if(W[27]!==1)throw Error("monic");
  const b=KS.map((K,j)=>Number(!divP(scaled(2+2*j,K,9),W,9)[1].some(Boolean)));bins[b[0]+2*b[1]]++;if(b[0]&&b[1])lifts.push({u,w,KS});
 }
 return {bins,lifts};
}
const base=[possible(1,2,1,2),possible(2,2,0,4)];
console.log({mod9:base.map(x=>x.bins)});

if(JSON.stringify(base.map(x=>x.bins))!=="[[720,0,9,0],[720,9,0,0]]")throw Error("lift certificate");
```
