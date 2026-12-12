# Any finite moment bank misses the entire Jeffries roll grid

**Proved.** Fix the number n of dice, maximum roll count m, and an
integer K≥1. There is a moment vector M, depending on n,m,K but
not on the requested schedule, with the following property. Every
finite schedule of pairwise wins, losses, and ties under unequal
sample-mean roll counts 1≤t,u≤m is realized by positive-integer fair
dice all having the same **first K face moments M**. Even the choice
between two opposite schedules does not require changing that moment
vector. With exact signed margins, one fixed support per die and an
open rational neighborhood of the zero table work simultaneously.
On the win/loss/tie grid the wins can be strict majorities, still
with a common schedule-independent moment vector.

This extends the [unequal-roll Jeffries grid](https://github.com/eliottcassidy2000/math/blob/6b375754a064188ca4274b94efa7ac713c47651c/05-knowledge/results/nemenyi_jeffries_unequal_roll_sample_mean_tournaments_20261212.md),
itself based on the catalogue's
[equal-roll construction](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/jeffries-dice-tournaments/proof.md).
The distinction is stronger than equal mean or variance, familiar from
[Finkelstein–Thorp](https://www.math.uci.edu/~mfinkels/dice9.pdf)
and [Yakusheva](https://www.mathnet.ru/php/archive.phtml?jrnid=mgta&option_lang=eng&paperid=309&wshow=paper).
As in the [pairwise-blind triple example](https://app.slack.com/archives/C0CR5PHT4LR/p1797091150095849),
the point is not that a particular statistic is a poor predictor:
an entire chosen readout can stay exactly fixed while the comparison
structure changes arbitrarily. Here the blind readout is any fixed
finite initial list of moments, not the full distribution.

## 1. Set the coordinate scales first

Use the two-sided private gates from the unequal-roll proof. Gate
g=(i,j,r,s) has four high coordinates a,b,c,d and one private low
sign coordinate. The first die's biased rows B,C have high vectors
r d−(r−1)a and c, with respective low sign means x_g,−x_g; each
high sign in each row has probability p. Its unbiased row is ±a.
The second die has ±b and ±(s d−(s−1)b), all unbiased.
At a high equality nonzero signed counts in B and E require
at least r and s rolls respectively, so at the exact gate the
response coefficient is 2rs p^(r+s).

We add two sorts of high coordinates below, all above every low
coordinate. Before choosing *any* probabilities, fix all these
coordinates, their order, and the radix Q=4m³+2. Thus all signed
integer labels and the encoded magnitude ℓ_g of each private low
digit are fixed. A new unit coordinate is a distinct power of Q;
two consecutive ones are U and Q U, in some order. All coordinate
bounds in the roll comparison stay the same: every new face has a
unit high vector with at most one low sign. The original lexicographic
comparison and its base-Q encoding still agree.

## 2. Make each gate's odd moments vanish without closing it

For one row with encoded high values ±H, low values ±ℓ and low mean x,
an odd jth moment is proportional to

    x Σ_{u odd, 1≤u≤j} binom(j,u) ℓ^u H^(j−u).

This follows by averaging over the two high signs: only even powers
of H survive, and the remaining power of the low sign is odd.
An even jth moment is independent of x for the same reason.
In the biased pair B,C, whose encoded highs are H_B,H_C, the
s=0 contribution to H^(2s) already cancels because their masses
are equal and their biases are opposite.

Write L=floor((K−1)/2). For each gate add L auxiliary pairs of rows
to the first die. For pair j take high magnitudes U_j,V_j=Q U_j
on two new private unit coordinates, and use that gate's same low
coordinate, with opposite means. Choose rational signed weights t_j
by solving

    Σ_j t_j (U_j^(2s)−V_j^(2s))
         = −(H_B^(2s)−H_C^(2s)),     1≤s≤L.

The coefficient matrix has an invertible Vandermonde factor:
take 1−Q^(2s) out of row s and U_j² out of column j.
A pair uses probability p|t_j| for each high sign in each row,
and if t_j<0 exchange which row receives low mean +x_g and −x_g.
The s=0 terms still cancel pair by pair. Thus for every x_g all odd
moments through K contributed by the biased rows of that gate are
exactly zero. Decoys with zero t_j may be omitted.

These auxiliary rows do not affect the response formula. At a high
equality every decoy's signed count must be zero, because it has a
private unit coordinate and only its owner uses that coordinate.
On a dormant gate, the B and C signed counts also vanish, as in the
previous proof. Swap the two rows in each biased pair and reverse
the low signs, keeping high signs. The operation preserves each
zero signed count, all probabilities (masses agree in each pair),
and reverses the low read. At the active gate all r+s rolls are
already committed to the old rows, so no decoy can fire. Hence the
response remains triangular with the exact same diagonal
2rs p^(r+s).

## 3. Match the even moments with unbiased padding

Put J=floor(K/2). Reserve J further high unit coordinates of distinct
magnitudes Z_1,...,Z_J, now shared by all dice. The even moments through
K of the gate rows, normalized by p, form a fixed rational vector
v_i for die i, independent of x. For every die solve

    Σ_j 2 c_ij Z_j^(2s) = −v_(i,s),     1≤s≤J.

The coefficient matrix is again invertible after factoring Z_j²
from each column. At ±Z_j give each sign probability
1/(8J)+p c_ij, with no low coordinate. If J=0 simply omit this
step. Choose a common rational p>0 so small that every padding
probability is positive and the total gate and padding masses are
less than one on each die. This is possible since the padding
baseline has total mass 1/4 and there are finitely many fixed
rational coefficients. Assign the remaining mass to zero.

Now every even moment through K equals the moment of the same
padding baseline, while all the odd moments through K vanish.
In particular the common moment vector was fixed *before* solving
for the schedule. The shared padding rows are unbiased and occupy
only separate high coordinates. They may have matching counts
between the two dice, but cannot interfere with the original gate
equations, which use their own coordinates. They do not enter a
dormant-gate swap and cannot occur in any active event that uses
every roll. Thus exact prescriptions are still solved in order
of t+u. The triangular system has rational coefficients and
nonzero diagonal for the fixed p, so all sufficiently small rational
target margins admit parameter vectors |x_g|<1/2. The dice have
fixed finite support throughout that open set.

The signed integer encoding can now be shifted by one common
integer to make all labels positive. Equal moments through K
survive a common affine change by the binomial identity; sample
means preserve their order under that change. Rational masses
give a fair finite face multiset by clearing a common denominator.
Use one sufficiently small positive rational margin for all
prescribed wins and losses, its negative for losses, and zero
for ties. One fixed symmetric-dither refinement for that margin,
as in the unequal-roll proof, suppresses draws while preserving
the margins. It preserves common moments because each die receives
the same independent added digit, and its refinement scale is
fixed across sign tables. Thus the moment vector after refinement
can also be chosen independently of the sign table.

For equal roll counts, taking independent sample means preserves
the moment equalities through K across the dice. For unequal roll
counts, the moment predictions for each die at each count are
still determined by the one common face-moment vector and the
given count; they do not depend on the programmed schedule.
There is no assertion that two unequal counts give the same
variance, or that matching all moments on a fixed finite support
would leave any freedom.

## Replay

The replay chooses all digit positions before solving the rational
Vandermonde systems, then computes exact integer distributions and
solves the margins directly. Five exact instances checked 27 gate responses, 27 prescribed comparisons,
and 28 joint moment constraints, reaching moment nine.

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
function plan(n,m,k,G){
 const odd=Math.floor((k-1)/2),ev=Math.floor(k/2),count=G.length;
 const high=count*(4+2*odd)+ev,Q=BigInt(4*m**3+2);
 const pow=Array.from({length:high+count},(_,i)=>Q**BigInt(high+count-i-1));
 const S=Array.from({length:n},()=>[]);
 const row=(i,H,lo=0n,t=-1,sg=0n,w=integer(1n))=>S[i].push({H,lo,t,sg,w});
 G.forEach(({i,j,r,s},g)=>{
  const u=g*(4+2*odd),[a,b,c,d]=pow.slice(u,u+4),lo=pow[high+g];
  const H=BigInt(r)*d-BigInt(r-1)*a;
  row(i,a); row(i,H,lo,g,1n);row(i,c,lo,g,-1n);
  row(j,b);row(j,BigInt(s)*d-BigInt(s-1)*b);
  const pairs=Array.from({length:odd},(_,j)=>pow.slice(u+4+2*j,u+6+2*j));
  const coeff=solve(Array.from({length:odd},(_,j)=>pairs.map(([U,V])=>U**BigInt(2*j+2)-V**BigInt(2*j+2))),
                    Array.from({length:odd},(_,j)=>integer(c**BigInt(2*j+2)-H**BigInt(2*j+2))));
  pairs.forEach(([U,V],j)=>{const x=coeff[j][0]<0n?-1n:1n,w=absR(coeff[j]);
    row(i,U,lo,g,x,w);row(i,V,lo,g,-x,w);
  });
 });
 const pads=pow.slice(high-ev,high),E=Array.from({length:ev},(_,j)=>pads.map(H=>2n*H**BigInt(2*j+2)));
 const coeff=S.map(rows=>solve(E,Array.from({length:ev},(_,j)=>{
   const t=BigInt(2*j+2);
   return neg(rows.reduce((s,{H,lo,w})=>addR(s,mulR(w,integer((H+lo)**t+(H-lo)**t))),zero));
 })));
 const cap=S.map((rows,i)=>rows.map(r=>r.w).concat(coeff[i].map(absR)).reduce(addR,zero))
  .reduce((p,[a,b])=>{const v=(a+b-1n)/b;return p>v?p:v;},0n);
 const P=16n*BigInt(ev+1)*(1n+cap),shift=pow[0]*BigInt(m+2);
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
for(const [n,m,k] of [[2,2,2],[2,2,5],[2,2,8],[3,2,4],[3,1,9]]) {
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
return {checks,counts,moments,varianceCases};
})());
```
