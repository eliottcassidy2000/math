# Jeffries comparison schedules on a two-dimensional roll grid

**Proved.** Fix n distinct dice and a maximum sample size m. It is
possible to prescribe independently the win, loss, or tie for each
ordered choice of sample sizes (r,s) in {1,...,m}² for every pair of
distinct dice i<j, when the comparison uses the **sample means**.
The same n fair dice realize the entire grid. They can have positive
integer labels, equally many faces, and the same expected face value.
Wins can be strict majorities. More strongly, every sufficiently small
rational array of signed margins on that grid is realized exactly.

This extends the catalogue's
[Jeffries equal-roll schedule proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/jeffries-dice-tournaments/proof.md):
at r=s comparison of sample means is just comparison of sums.
Their private-gate construction charges the full roll budget on one
side and a single high-coordinate row on the other. Here a private
gate enforces *both* minimum roll budgets before its sign is visible,
and the gains remain triangular in r+s. This is not a claim about
infinite schedules, hypertournament winner rankings, or unequal raw
sums with positive faces. In fact for positive raw sums the margin
is monotone increasing in the first count and decreasing in the
second, so an arbitrary grid is impossible.

## 1. Two-sided private gate

For n=1 there are no comparisons. Otherwise work first with integer
vectors ordered lexicographically. For every g=(i,j,r,s), i<j and
1≤r,s≤m, use four private high coordinates with unit vectors
a,b,c,d and one private low coordinate. Put all high coordinates
before all low coordinates; order the low ones by increasing r+s,
breaking ties in any fixed way. Set p=1/[8m²(n−1)]. At this gate the
following are alternative single-roll rows of its two owners:

| Die | Row | High vector | Private low digit |
|---|---|---|---|
| i | A | ±a | 0 |
| i | B | ±(r d−(r−1)a) | sign of mean x_g |
| i | C | ±c | sign of mean −x_g |
| j | D | ±b | 0 |
| j | E | ±(s d−(s−1)b) | 0 |

Each of the two high signs in any row has probability p; the low
digit in that row is independent of the high sign. All other
coordinates vanish. Gates are alternatives, not simultaneous rows.
Each die owns at most m²(n−1) gates and spends at most 6p at any one
of them. Put the remaining probability on the zero vector.
Every die has expectation zero in all its vector coordinates:
the high signs balance, and each owner's two low biases have the
same mass and opposite means.

Let W_ij(t,u) be the signed margin for t rolls of i and u of j.
Compare the cross-multiplied vectors u·sum_i and t·sum_j.
Their high difference is symmetric about zero, so a nonzero high
difference makes zero net contribution. On a high equality use
A,B,C,D,E also for the signed counts of the five rows in any gate.
The private-coordinate equations are

    A=(r−1)B,   D=(s−1)E,   C=0,   u r B=t s E.

Here t and u are the actual counts of the compared dice. If a gate
owner is absent from that comparison, its counts are zero; for an
owner present on the other side the sign of all its terms reverses
together, without changing the vanishing conditions. Thus a gate
with B≠0 or E≠0 must belong to the compared pair. It requires at least
r|B| rolls of its first owner and s|E| rolls of its second. These are
two independent lower bounds, not just a bound on t+u.

At the requested test (t,u)=(r,s), a nonzero active gate has B=E=±1
with the same sign, and every roll on both sides lies in that gate.
There are r slots for the single B row and s slots for the single E
row, with two common high signs. This event has probability
2rs p^(r+s). The sole nonzero low digit is in row B and its sign has
mean x_g; cross multiplication by s>0 leaves that sign unchanged.

## 2. No other gate on the same layer leaks through

At total roll count t+u, the only gate of total depth at least t+u
with nonzero B or E is the exact gate (i,j,t,u), by the preceding
separate inequalities. Remove its active outcomes. For every other
outcome on a high equality, *all* signed counts at *every* gate with
depth at least t+u are then zero. If any earlier low digit is nonzero,
the comparison is already decided, and its expectation depends only
on earlier parameters.

Otherwise, simultaneously at every such later-or-equal gate, swap
rows B and C, retaining their individual high signs and reversing
their low signs. Their signed counts were both zero, so this preserves
the high equality and the inactive condition even when many such
rows occur. It preserves every outcome probability, since the two rows
have the same mass and opposite low means. It negates all remaining
low differences, so their expected contribution is zero. Thus

    W_ij(t,u) = P_ij,t,u(parameters at depths <t+u)
                + 2tu p^(t+u) x_(i,j,t,u).

P is a rational polynomial, zero at the origin, since the unperturbed
dice are fully symmetric about zero. Solve for all unknowns in
increasing total depth. Distinct pairs, and distinct asymmetric
count pairs on the *same* depth, need no ordering among themselves.

For an explicit sufficient neighborhood put c*=2p^(2m) and
L=(m+1)/c*. If the largest desired margin has size at most
1/[2 L^(2m−1)], all solved parameters have size at most 1/2.
To see this, changing the earlier parameters from zero to values
bounded by ξ changes either single-roll law by total variation at
most 2p·m²(n−1)ξ=ξ/4. For at most 2m independent rolls the change
in the expectation of a sign is at most mξ. Thus at each depth
the previous bound is multiplied by at most L, after including
the target magnitude and dividing by c*. There are 2m−1 depths.
The solution stays rational for rational targets.

## 3. Ordinary dice and majority

Encode signed digits in base Q=4m³+2 in their lexicographic order.
In a cross-multiplied comparison every coordinate difference has
magnitude at most 2m³. The full contribution below a first nonzero
digit is therefore smaller than one unit of that digit. This integer
encoding preserves the comparison and equality. Add the same
integer to each label to make them positive. Translation does not
affect sample-mean comparisons even with unequal sample sizes.
Every die then has the same expected integer label. Clearing the
common denominator produces equiprobable faces, with repetition
allowed, and the same number of faces for every die.

If desired, replace every face z by L_1 new faces
(m² L_1+1)z+h for 0≤h<L_1. The base factor protects every strict
comparison of old sample means. Conditional on equality of old
means, both extra sample means of uniform digits are symmetric about
(L_1−1)/2, so their difference is symmetric even when the counts
differ. The signed margins stay unchanged. The draw probability
is at most 1/L_1: expose every extra summand except one, after
which at most one value of that uniform digit can give equality.
Choose L_1 larger than the reciprocal of the smallest nonzero
prescribed margin. Then a positive margin gives win probability
strictly above 1/2. The expected face values remain equal.

## 4. Finite exact replay

The code enumerates actual integer-sum distributions of the dice before
the optional draw-suppressing refinement, with exact rational weights.
It checks 25 triangular identities against full direct margins
and solves 25 prescribed comparisons, 14 off the diagonal in
the roll-count grid. One two-dice instance ties the equal-count
comparisons, but makes die i beat j at counts (1,2) and lose at
(2,1), a table impossible for positive raw sums.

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
function build(n,m,G,x){
 const K=G.length,B=BigInt(4*m**3+2),P=BigInt(8*m*m*(n-1));
 const pow=Array.from({length:5*K},(_,i)=>B**BigInt(5*K-1-i));
 const D=2n*P*x.reduce((s,t)=>lcm(s,t[1]),1n);
 const ds=Array.from({length:n},()=>new Map());
 const add=(M,a,b)=>{if(b)M.set(a,(M.get(a)??0n)+b);};
 G.forEach(({i,j,r,s},k)=>{
  const [a,b,c,d]=pow.slice(4*k,4*k+4),lo=pow[4*K+k], [u,v]=x[k];
  for(const pm of [-1n,1n]){
   add(ds[i],pm*a,D/P);
   add(ds[j],pm*b,D/P);
   add(ds[j],pm*(BigInt(s)*d-BigInt(s-1)*b),D/P);
   for(const t of [-1n,1n]){
    add(ds[i],pm*(BigInt(r)*d-BigInt(r-1)*a)+t*lo,D/(2n*P*v)*(v+t*u));
    add(ds[i],pm*c+t*lo,D/(2n*P*v)*(v-t*u));
   }
  }
 });
 for(const M of ds){
  const mass=[...M.values()].reduce((a,b)=>a+b,0n);
  add(M,0n,D-mass);
  if([...M].reduce((s,[z,w])=>s+z*w,0n))throw Error("nonzero mean");
 }
 const floor=ds.flatMap(M=>[...M.keys()]).reduce((u,v)=>u<v?u:v,0n),L=1n-floor;
 const tables=ds.map(M=>{
  const h=[[[0n,1n]]], die=[...M].map(([z,w])=>[z+L,w]);
  for(let t=1;t<=m;t++){
   const J=new Map();
   for(const [x,y] of h[t-1])for(const [z,w] of die)add(J,x+z,y*w);
   h.push([...J].sort(([u],[v])=>u<v?-1:u===v?0:1));
  }
  return h;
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
let identities=0,entries=0,offDiagonal=0;
for(const [n,m] of [[2,2],[2,3],[3,2]]) {
 const G=gates(n,m),xx=G.map((_,k)=>rat(BigInt(k%5-2),5n)),full=build(n,m,G,xx);
 for(let t=2;t<=2*m;t++){
  const low=xx.map((v,k)=>G[k].r+G[k].s<t?v:zero),lowModel=build(n,m,G,low);
  for(let k=0;k<G.length;k++)if(G[k].r+G[k].s===t){
   const {r,s}=G[k],base=margin(lowModel,G[k]);
   const linear=rat(2n*BigInt(r*s)*xx[k][0],BigInt(8*m*m*(n-1))**BigInt(t)*xx[k][1]);
   if(!eq(sub(margin(full,G[k]),base),linear))throw Error("triangular identity");
   identities++;
  }
 }
 const eta=1n<<160n, wanted=G.map(({i,j,r,s},k)=>rat(BigInt(n===2&&m===2?Math.sign(s-r):(k+i+2*j+r+2*s)%3-1),eta));
 const x=G.map(()=>zero);
 for(let d=2;d<=2*m;d++){
  const low=build(n,m,G,x);
  for(let k=0;k<G.length;k++)if(G[k].r+G[k].s===d) {
   const {r,s}=G[k],v=sub(wanted[k],margin(low,G[k]));
   x[k]=rat(v[0]*BigInt(8*m*m*(n-1))**BigInt(d),v[1]*2n*BigInt(r*s));
   if(x[k][0]<-x[k][1]||x[k][0]>x[k][1])throw Error("not small");
  }
 }
 const solved=build(n,m,G,x);
 G.forEach((g,i)=>{if(!eq(margin(solved,g),wanted[i]))throw Error("target");entries++;offDiagonal+=Number(g.r!==g.s);});
}
return {identities,entries,offDiagonal};
})());
```
