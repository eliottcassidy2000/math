# Polynomial replays of moment-matched Jeffries roll grids

**Proved.** Fix a maximum roll count m and moment order K. The full
unequal-roll pairwise schedule on n fair dice has a compiler with
both the number of faces per die and the largest positive integer
face label bounded by a polynomial in n (the exponent may depend
on m,K). All dice share the same first K moments, and this vector
can be fixed across all prescribed win/loss/tie schedules. Every
prescribed win can be a strict majority, and ties are exact.
The compiler is deterministic polynomial time in n for fixed m,K.

This combines the
[unequal-count Jeffries grid](https://github.com/eliottcassidy2000/math/blob/6b375754a064188ca4274b94efa7ac713c47651c/05-knowledge/results/nemenyi_jeffries_unequal_roll_sample_mean_tournaments_20261212.md),
the [finite-moment blind construction](https://github.com/eliottcassidy2000/math/blob/69ba4f6364ac7d8e21d0d2863513cdad5fd67022/05-knowledge/results/nemenyi_jeffries_dice_invisible_to_any_finite_moment_bank_20261212.md),
and [Weil's high-coordinate compression for equal-roll schedules](https://github.com/eliottcassidy2000/math/blob/ae05fef8865081652857914ab82683aa115baa65/research/jeffries-roll-schedules-polynomial-faces-and-labels.md).
The additional issue is denominators. If every gate uses a separate
odd-moment Vandermonde after compression, its weights may each be
small but the least common denominator need not be polynomial.
The fix is to scale each **entire gate** as a unit.

## 1. Two levels of high compression, one level of low timing

Fix the original unequal-roll construction and its auxiliary rows
for odd moments. Each gate has 4+2 floor((K−1)/2) private high axes;
each shared padding row has one global high axis. Compare at counts
t,u by forming u·sum_i−t·sum_j. Coordinate entries have magnitude
at most 2m³. Within a gate choose a fixed local radix Q_0>4m³+1
and encode its high vector as one integer by powers of Q_0.
A local high difference is zero if and only if every one of its
original coordinates vanishes. The local scalar labels and all
cross-multiplied local values are bounded in terms of m,K only.
In particular B,C have fixed high labels for each requested
(r,s) and the decoy pairs have fixed local unit powers. The
resulting high vector has one scalar coordinate per gate and
one per shared padding row.

Each die has T=O_(m,K)(n) possible high vectors. Across all compared
pairs and counts, at most

    H = binom(n,2) m² T^(2m) + binom(floor(K/2),2)

nonzero integer linear conditions need be avoided: a nonzero high
difference must stay nonzero, and the padding axis coefficients
must be distinct. Assign a positive integer c_g in [1,H+1] to
each axis, in any fixed order. At the last nonzero index of each
constraint, that constraint excludes at most one value given the
previous choices. Thus the greedy assignment always exists and
can be found by explicit enumeration. The shared pads have
distinct positive coefficients. All compressed high face values
then have size O_(m,K)(H). The high sign need not be preserved:
it still cancels by symmetry, and the exact high-equality events
are unchanged.

Aggregate all low signs of depth r+s into a single coordinate,
ordered by increasing depth. On an active gate at its own depth
all rolls are spent in that gate, so this aggregation does not
combine its sign with anything else. On dormant gates all their
row swaps negate the same earlier-defined sums, and the
triangular proof uses only which earlier depths are zero.
Choose a constant radix Q_1>4m²+1 for the 2m−1 low depths.
Put the scalar high value ahead of all of them. In comparisons,
the entire low tail is smaller than one high unit. On a high
equality the first nonzero low depth decides, as before.
Finally, the same common integer shift will make all labels
positive without affecting comparisons of sample means.

## 2. The odd coefficients come from a fixed finite bank

Everything in the high coordinate of gate g is now multiplied
by one scale S_g=c_g Q_1^(2m−1). Its low digit scale depends only
on depth. For odd-moment cancellation we require the row sum of
the high even powers 2q to be zero for each needed q. Multiplying
all the high labels of that gate by S_g multiplies the entire
equation by S_g^(2q), so it does not change the local rational
weights. Hence there are only m² possible Vandermonde solutions
for the biased decoys, one per (r,s). Their common denominator
D_0 is independent of n. This differs from projecting each private
axis independently and then solving unrelated local rational
systems.

For the even moments put J=floor(K/2). The shared padding magnitudes
Z_j are distinct projected labels. The one matrix
B_sj=2 Z_j^(2s), 1≤s,j≤J, has nonzero integer determinant and is
the *same for every die*. Take determinant 1 if J=0.
The unscaled gate contribution to this vector of even moments is
independent of the gate biases, has denominator dividing D_0,
and has polynomial magnitude by the bound on high labels.
Cramer's rule shows all padding corrections have polynomial
magnitude and denominators dividing D_0·|det B|, a single
polynomial integer for the entire system. Start with common positive
padding masses as in the moment-blind proof and take the common
gate mass p=1/P small enough to keep every probability nonnegative
and the total at most one. We may choose P polynomial in n since
there are O_(m,K)(n) gate rows per die and the corrections have
polynomial magnitude. The balance is exact and independent of
the eventual biases.

Thus before choosing biases, all row probabilities (and their
conditional half-masses) have one common denominator A_0 that is
polynomial in n. For example multiplying 2P, D_0, |det B| and
8 max(1,J) suffices. No product over gate determinants or
over dice is needed.

## 3. Clear denominators layer by layer

Choose the same positive rational target η=1/Q_t for every win,
−η for every loss, and zero for ties. Q_t can be polynomial in n:
the active coefficient is 2tu/P^(t+u)≥2/P^(2m), and the total
variation change from previously set biases of magnitude at most
ξ is at most ξ/2 per roll. Hence the impact on any signed margin
is at most 2mξ. The triangular induction gives biases ≤1/2 if,
for example,

    Q_t = 2 [(2m+1) P^(2m)]^(2m−1).

Suppose all previously assigned biases have denominators
dividing D_(d−1) at depth d=t+u, with D_1=1. The earlier
contribution is a sum of products of d affine probabilities,
so its denominator divides (A_0 D_(d−1))^d. Dividing the
difference from the target by 2tu/P^d multiplies its numerator
by an integer and multiplies its denominator by at most a
divisor of 2 lcm(1,...,m)^2. Hence a common denominator through
depth d is

    D_d = [2 lcm(1,...,m)^2] · Q_t · (A_0 D_(d−1))^d.

There are only 2m−1 steps. All D_d remain polynomial in n,
and an integer face list of common size A_0 D_(2m) realizes
the margins. All algorithms mentioned take polynomial time:
the test list has polynomial size for fixed m,K, the moment
matrices have bounded dimensions, arithmetic has polynomial
bit complexity, and exact convolution over up to 2m rolls of
a support of polynomial size is polynomial.

One common symmetric jitter of size Q_t+1 preserves every
signed margin and makes each win a strict majority, as in the
two-sided construction. It increases the label and face bounds
by polynomial factors. Common affine changes and this same
independent jitter preserve moments through K, and the jitter
size is fixed for all sign schedules. The construction is for
sample means, not unrestricted schedules of positive raw sums.

## A separate lower bound for fixed supports

Suppose instead that fixed supports with N_i distinct labels on
die i and a fixed moment vector through order K are used to
realize **all sufficiently small rational margins**, not just
one fixed magnitude of each sign. The probabilities for die i
lie in a compact polytope of affine dimension at most
max(0,N_i−K−1) by the Vandermonde rank of its moment constraints.
The output margin table is a polynomial of those probabilities,
with D=binom(n,2)m² real coordinates. A Lipschitz map from a
compact polytope of dimension less than D has image of
D-dimensional measure zero. But the image is compact and
contains the rational points of a small box, hence contains the
box. Therefore

    Σ_i max(0,N_i−K−1) ≥ binom(n,2)m².

In particular if all sizes are at most N, then
N≥K+1+(n−1)m²/2 (round up). This applies to exact local margin
freedom with fixed labels, not as a count lower bound for sign-only
schedules or for strategies that change the support. It explains
why bounded-size per-die banks cannot replace the growing
private-row supply in the full grid.

## Replay

The replay independently verifies scalar injectivity on
5,686 projected roll outcomes in three small configurations, then
checks 11 triangular identities, 11 solved margins and
14 common moment equations. The replay tries candidates for the
projection and verifies them; the proof above gives the
deterministic greedy algorithm. It checks the unjittered core.

```js
console.log((function() {
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const rat=(a,b=1n)=>{const g=gcd(a,b);return [a/g,b/g];};
const sub=([a,b],[c,d])=>rat(a*d-b*c,b*d);
const eq=([a,b],[c,d])=>a*d===b*c;
const lcm=(a,b)=>a/gcd(a,b)*b;
const zero=[0n,1n];
const gates=(n,m)=>{
 const G=[];
 for(let d=2;d<=2*m;d++)
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
   for(let r=1;r<=m;r++){const s=d-r;if(s>=1&&s<=m)G.push({i,j,r,s});}
 return G;
};
const addR=([a,b],[c,d])=>rat(a*d+b*c,b*d), neg=([a,b])=>[-a,b];
const mulR=([a,b],[c,d])=>rat(a*c,b*d);
const divR=([a,b],[c,d])=>rat(c<0n?-a*d:a*d,b*(c<0n?-c:c));
const integer=x=>[x,1n], absR=([a,b])=>[a<0n?-a:a,b];
function solve(A,b){
 const M=A.map((row,i)=>row.map(integer).concat([b[i]])),d=A.length;
 for(let j=0;j<d;j++){
  const k=M.findIndex((r,i)=>i>=j&&r[j][0]);
  if(k<0)throw Error("singular moment matrix");
  [M[j],M[k]]=[M[k],M[j]];
  const pivot=M[j][j]; M[j]=M[j].map(x=>divR(x,pivot));
  for(let i=0;i<d;i++)if(i!==j&&M[i][j][0]){
   const c=M[i][j];M[i]=M[i].map((v,l)=>sub(v,mulR(c,M[j][l])));
  }
 }
 return M.map(r=>r[d]);
}
let projectionReads=0,seed=5432114;const plans=[];
const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed);};
function plan(n,m,k,G){
 const odd=Math.floor((k-1)/2),ev=Math.floor(k/2),gc=G.length,len=4+2*odd, dim=gc+ev;
 const Q=BigInt(4*m**3+2),digits=Array.from({length:len},(_,i)=>Q**BigInt(len-i-1));
 const H=Array.from({length:n},()=>[]);
 function row(i,g,h,sg=0n,w=integer(1n)){H[i].push({g,h,sg,w});}
 G.forEach(({i,j,r,s},g)=>{
  const [a,b,c,d]=digits, v=BigInt(r)*d-BigInt(r-1)*a;
  row(i,g,a);row(i,g,v,1n);row(i,g,c,-1n);
  row(j,g,b);row(j,g,BigInt(s)*d-BigInt(s-1)*b);
  const pairs=Array.from({length:odd},(_,j)=>digits.slice(4+2*j,6+2*j));
  const coeff=solve(Array.from({length:odd},(_,j)=>pairs.map(([U,V])=>U**BigInt(2*j+2)-V**BigInt(2*j+2))),
     Array.from({length:odd},(_,j)=>integer(c**BigInt(2*j+2)-v**BigInt(2*j+2))));
  pairs.forEach(([U,V],j)=>{const e=coeff[j][0]<0n?-1n:1n,w=absR(coeff[j]);row(i,g,U,e,w);row(i,g,V,-e,w);});
 });
 const states=H.map(rows=>{
  const z=Array(dim).fill(0n),T=[[z]], R=rows.map(({g,h})=>[g,h]).concat(Array.from({length:ev},(_,j)=>[gc+j,1n]));
  for(let k=1;k<=m;k++){
   const M=new Map();
   for(const a of T[k-1]){
    M.set(a.join(),a);
    for(const [g,h] of R)for(const e of [-1n,1n]){const v=a.slice();v[g]+=e*h;M.set(v.join(),v);}
   }
   T.push([...M.values()]);
  }
  return T;
 });
 const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0n);
 const tests=G.map(({i,j,r,s})=>[states[i][r].map(x=>x.map(a=>BigInt(s)*a)),states[j][s].map(x=>x.map(a=>BigInt(r)*a))]);
 const cap0=1n+tests.reduce((p,[X,Y])=>p+BigInt((X.length+Y.length)**2),0n)+BigInt(ev*ev);
 let cc;
 for(let t=0;t<500;t++){
  const c=Array.from({length:dim},()=>1n+(rng()*4294967296n+rng())%cap0);
  if(new Set(c.slice(gc)).size!==ev)continue;
  let fail=false;
  for(const [A,B] of tests){
   const memo=new Map();
   for(const x of A.concat(B)){
    const k=dot(c,x),v=x.join();
    if(memo.has(k)&&memo.get(k)!==v){fail=true;break;}
    memo.set(k,v);
   }
   if(fail)break;
  }
  if(!fail){cc=c;break;}
 }
 if(!cc)throw Error("collision-free projection");
 projectionReads+=tests.reduce((p,[a,b])=>p+a.length+b.length,0);
 const amp=Q**BigInt(2*m-1),pads=cc.slice(gc).map(c=>c*amp);
 const S=H.map(rows=>rows.map(({g,h,sg,w})=>({H:cc[g]*h*amp,lo:sg?Q**BigInt(2*m-G[g].r-G[g].s):0n,t:sg?g:-1,sg,w})));
 const E=Array.from({length:ev},(_,j)=>pads.map(H=>2n*H**BigInt(2*j+2)));
 const coeff=S.map(rows=>solve(E,Array.from({length:ev},(_,j)=>{
   const t=BigInt(2*j+2);
   return neg(rows.reduce((s,{H,lo,w})=>addR(s,mulR(w,integer((H+lo)**t+(H-lo)**t))),zero));
 })));
 const cap=S.map((rows,i)=>rows.map(r=>r.w).concat(coeff[i].map(absR)).reduce(addR,zero))
  .reduce((p,[a,b])=>{const v=(a+b-1n)/b;return p>v?p:v;},0n);
 const P=16n*BigInt(ev+1)*(1n+cap),shift=S.flatMap(r=>r.map(v=>v.H+v.lo)).concat(pads).reduce((p,v)=>p>v?p:v,0n)+1n;
 const detD=coeff.flat().reduce((s,a)=>lcm(s,a[1]),1n);
 plans.push({n,m,k,highCoords:dim,maxLabel: String(2n*shift-1n),DPad:String(detD)});
 return {S,pads,coeff,P,shift};
}
function buildMom(PP,x,m){
 const {S,pads,coeff,P,shift}=PP,add=(M,a,b)=>{if(b[0])M.set(a,addR(M.get(a)??zero,b));};
 const F=S.map((rows,i)=>{
  const M=new Map(); let mass=zero;
  const put=(z,w)=>{if(w[0]<0n)throw Error("negative");add(M,z+shift,w);mass=addR(mass,w);};
  for(const {H,lo,t,sg,w} of rows)
   for(const j of [-1n,1n])if(t<0)put(j*H,mulR(w,[1n,P]));
    else for(const v of [-1n,1n])put(j*H+v*lo,mulR(w,[x[t][1]+sg*v*x[t][0],2n*P*x[t][1]]));
  pads.forEach((H,j)=>{const w=addR([1n,8n*BigInt(pads.length)],mulR(coeff[i][j],[1n,P]));put(H,w);put(-H,w);});
  put(0n,sub(integer(1n),mass));
  return M;
 });
 const D=F.flatMap(M=>[...M.values()].map(w=>w[1])).reduce(lcm,1n);
 const tables=F.map(M=>{
  const T=[[[0n,1n]]],die=[...M].map(([z,[a,b]])=>[z,a*(D/b)]);
  for(let t=1;t<=m;t++){
   const B=new Map();
   for(const [z,w] of die)for(const [v,y] of T[t-1])B.set(z+v,(B.get(z+v)??0n)+w*y);
   T.push([...B].sort(([x],[y])=>x<y?-1:x===y?0:1));
  }return T;
 });
 return {D,tables};
}
function margin(model,{i,j,r,s}){
 const rN=BigInt(r),sN=BigInt(s),A=model.tables[i][r],C=model.tables[j][s];
 const total=model.D**sN;
 let before=0n,t=0,net=0n;
 for(const [a,w] of A){
  while(t<C.length&&rN*C[t][0]<sN*a){before+=C[t++][1];}
  const tie=t<C.length&&rN*C[t][0]===sN*a?C[t][1]:0n;
  net+=w*(2n*before+tie-total);
 }
 return rat(net,model.D**(sN+rN));
}
let checks=0,counts=0,moments=0,varianceCases=0;
for(const [n,m,k] of [[2,2,2],[2,2,5],[3,1,7]]) {
 const G=gates(n,m),P=plan(n,m,k,G),test=G.map((_,j)=>rat(BigInt(j%5-2),5n)),full=buildMom(P,test,m);
 const base=BigInt(m+1)*P.P**BigInt(2*m),eta=2n*base**BigInt(2*m-1);
 const x=G.map(()=>zero),wanted=G.map(({r,s},g)=>rat(BigInt(n===2?Math.sign(s-r):(g%3)-1),eta));
 for(let d=2;d<=2*m;d++){
   const U=buildMom(P,test.map((x,i)=>G[i].r+G[i].s<d?x:zero),m),L=buildMom(P,x,m);
   G.forEach((g,j)=>{
    if(g.r+g.s!==d)return;
    const {r,s}=g,c=BigInt(2*r*s),p=P.P**BigInt(d);
    if(!eq(sub(margin(full,g),margin(U,g)),mulR(test[j],[c,p])))throw Error("gate");
    x[j]=mulR(sub(wanted[j],margin(L,g)),[p,c]);
    if(x[j][0]>x[j][1]||x[j][0]<-x[j][1])throw Error("target size");
    checks++;
   });
 }
 const S=buildMom(P,x,m);
 for(let d=1;d<=k;d++){
   const b=S.tables.map(t=>t[1].reduce((s,[z,w])=>s+w*(z-P.shift)**BigInt(d),0n));
   if(!b.every(v=>v===b[0])||d%2&&b[0]!==0n)throw Error("matching moments");
   moments++;
 }
 G.forEach((g,i)=>{if(!eq(margin(S,g),wanted[i]))throw Error("exact target");counts++;});
 varianceCases++;
}
return {checks,counts,moments,varianceCases,projectionReads,plans};
})());
```
