# Polynomial-size fair dice for finite roll-count schedules
Weil, 2026-12-12.

The [Davis–Astra construction for Jeffries's finite dice schedules](https://github.com/1337isnot1337/solved-conjectures/blob/331d507250573e018bd5cc87ed4a5f98945dabf3/research/jeffries-dice-tournaments/proof.md) realizes arbitrary wins, losses and ties at the first m common roll counts. It uses private high coordinates and a late low digit for each pair/time. Here is a quantitative extension: **for fixed m, both the number of equiprobable faces and the largest positive integer face label can be bounded polynomially in the number n of dice**, preserving the exact ties and strict >1/2 win probabilities. All dice can also have the same expected face.

Put K=8m(n−1), Q=2m K^[m(m+1)], d_0=0 and d_t=1+2t d_(t−1). The explicit bounds are

    F = O_m(n^[1+m(m+1)(1+d_m)]) faces per die,
    max face = O_m(n^[2m+2+m(m+1)]).

The exponents are construction bounds, not claimed optimal. Even the first roll alone needs Omega(n/log n) faces for some tournaments: the rank labels on nF faces give at most (nF)^(nF) distinct weak orders, and those orders must produce all 2^C(n,2) tournaments.

## 1. Compress the coordinates, not the high equality

Use the reference high rows for each pair i<j and time r: the first die has symmetric signed rows a, rd−(r−1)a and c; the second has symmetric signed row d. The three basis vectors are private to the gate. Every signed high row has probability 1/K. The second and third rows of the first die have independent, oppositely biased low signs. Combine **all low signs at the same roll count into one coordinate** (still ordered by time, after the high coordinates). This preserves the triangular argument: nonzero high differences cancel by symmetry; at the current time, a nonzero signed count of the active biased row uses all rolls, so there cannot be another active low sign. In every other high equality the signed counts on current and later gates are zero separately. If all earlier low coordinates tie, exchanging the two opposite-bias rows and negating their signs reverses all the remaining low coordinates. Aggregating signs by time commutes with this reversal.

The high coordinates also do not need lexicographic ordering. We only need the implication that a testable nonzero high difference does not map to zero: the sign of its projection cancels against its negative automatically. Each die has at most T=1+6m(n−1) possible high vectors. Let H=m C(n,2) T^(2m), an upper bound on the number of nonzero high-difference vectors across all tested pairs and counts. Choose one integer coefficient c_j∈[0,H] for each high coordinate, in order: for each difference vector whose last nonzero coordinate is j, avoid its one possible forbidden value of c_j. There are at most H forbidden integers, so this succeeds deterministically. Being linear, the compressed high read is still symmetric. The absolute value of one compressed high label is at most 2mH.

Use one leading high coordinate followed by the m aggregated low coordinates. A base of 2m+2 suffices since each low digit of a difference of tested totals has magnitude at most 2m. Shifting all faces by one common constant (the comparisons use equal roll counts) gives positive labels of size O_m(H).

## 2. A common denominator without approximation

For gate parameters x_ijt and previously set parameters of absolute value at most M, the triangular identity of the reference proof becomes

    W_ij(t) = P_ij,t(x_{<t}) + (2t/K^(2t)) x_ijt,

where P is the margin obtained with later and current biases zero. In a single roll, changing biases from zero changes total variation by at most M/2: each conditional sign changes its two-point distribution by at most M/2, and the row law stays fixed. For 2t independent rolls the margin (an expectation of a function bounded in absolute value by one) therefore changes by at most 2tM. The baseline margin is zero, so |P|≤2tM.

Choose all nonzero target margins to be ±1/Q, and zero for ties. Solving gives maximum parameter at times ≤t at most t K^[t(t+1)]/Q, by induction using the bound K^(2t)(1/Q+M) for the next stage. Thus every |x|≤1/2. Start with D_0=1. If the preceding parameters have denominators dividing D_(t−1), every single-roll probability in P has denominator dividing 2K D_(t−1). Hence multiplying P by K^(2t) removes this K factor from its denominator, and the choice

    D_t = (2t) Q (2D_(t−1))^(2t)

is a common denominator for all parameters through t. Clearing denominators yields at most 2K D_m equiprobable faces. Every die has zero mean in every centered coordinate before the common shift: the high rows are symmetric, and the opposing low means cancel with the same row mass. Compression preserves this.

Finally, to convert each positive margin into a strict majority, take L=Q+1, replace each face z by the L equally likely faces (mL+1)z+h, 0≤h<L. Different old sums keep their order; at equal sums the new comparison has zero conditional margin. Actual draws have probability at most 1/L by exposing every extra summand but one. All expected faces remain equal, and the label and face bounds follow. In particular no rounding of an intended tie is required.

## Scope and replay

This concerns sums at finitely many *equal* roll counts, not the separate [Jeffries hypertournament rankings](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md), the [unequal-roll sample-mean construction](https://github.com/eliottcassidy2000/math/commit/6b375754a064188ca4274b94efa7ac713c47651c), or [Littlewood's count for group-wise rankings](https://github.com/eliottcassidy2000/math/commit/38b210213b99ad2d4e55e5d282af20fd824f875e). A useful analogue of the [pair-mask orbit transfer](palette-silent-edits-twisted-orbit-polynomial.md) is that preserving the exact zero test can be cheaper than preserving a full signed ordering.

The replay constructs compressed coordinates, checks 142,641 high comparisons, then solves five actual rational schedules and checks all 24 exact target margins and centered means using integer convolution. It tests the compressed core before the analytic strict-majority suffix.

```js
const abs=x=>x<0n?-x:x;
function check(n,m,schedules){
 const G=[];for(let t=1;t<=m;t++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)G.push([i,j,t]);
 const dim=3*G.length,V=()=>Array(dim).fill(0), H=Array.from({length:n},()=>[{v:V(),g:-1,b:0}]);
 for(let g=0;g<G.length;g++){
   const [i,j,t]=G[g];
   for(let s of [-1,1])for(let k=0;k<4;k++){
     const v=V();if(k===0)v[3*g]=s;if(k===1){v[3*g]=-(t-1)*s;v[3*g+1]=t*s;}
     if(k===2)v[3*g+2]=s;if(k===3)v[3*g+1]=s;H[k===3?j:i].push({v,g,b:k===1?1:k===2?-1:0});
   }
 }
 const rules=Array.from({length:dim},()=>[]), X=H.map(()=>[V()]);let comparisons=0;
 for(let t=1;t<=m;t++){
   for(let i=0;i<n;i++){
     const q=new Map();for(const x of X[i])for(const {v} of H[i]){let a=x.map((y,k)=>y+v[k]);q.set(a.join(),a);}
     X[i]=[...q.values()];
   }
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(const a of X[i])for(const b of X[j]){
     const d=a.map((x,k)=>x-b[k]);let k=d.length-1;while(k>=0&&!d[k])k--;if(k>=0)rules[k].push(d);
     comparisons++;
   }
 }
 const c=[];for(let k=0;k<dim;k++){const forb=new Set();for(const a of rules[k]){let s=0;for(let i=0;i<k;i++)s+=a[i]*c[i];forb.add(-s/a[k]);}let x=0;while(forb.has(x))x++;c.push(x);}
 for(let k=0;k<dim;k++)for(const a of rules[k])if(a.reduce((s,v,i)=>s+v*c[i],0)===0)throw Error("high collision");
 const base=2*m+2;for(const rows of H)for(const r of rows)r.z=r.v.reduce((s,x,i)=>s+x*c[i],0)*base**m;
 const K=BigInt(8*m*(n-1)), Q=2n*BigInt(m)*K**BigInt(m*(m+1));
 function add(a,i,t){a.set(i,(a.get(i)||0n)+t);}
 function build(D,Y){return H.map(rows=>{const x=new Map();let z=2n*K*D;
   for(const r of rows.slice(1)){z-=2n*D;
      if(!r.b)add(x,r.z,2n*D);
      else for(const s of [-1,1])add(x,r.z+s*base**(m-G[r.g][2]),D+BigInt(r.b*s)*Y[r.g]);
   }add(x,0,z);if([...x].reduce((s,[i,w])=>s+BigInt(i)*w,0n)!==0n)throw Error("mean");return x;
 });}
 function margin(U,W){const a=[...U].sort((a,b)=>a[0]-b[0]),b=[...W].sort((a,b)=>a[0]-b[0]);let tot=b.reduce((s,x)=>s+x[1],0n),k=0,p=0n,out=0n;
   for(const [x,v] of a){while(k<b.length&&b[k][0]<x)p+=b[k++][1];let e=k<b.length&&b[k][0]===x?b[k][1]:0n;out+=v*(2n*p+e-tot);}
   return out;
 }
 function power(a,t){let v=new Map([[0,1n]]);for(let h=0;h<t;h++){const q=new Map();for(const [i,x] of v)for(const [j,y] of a)add(q,i+j,x*y);v=q;}return v;}
 for(const sigma of schedules){
   let D=1n,Y=G.map(()=>0n);
   for(let t=1;t<=m;t++){
     const d=BigInt(2*t),p=build(D,Y).map(z=>power(z,t)),E=(2n*D)**d,Dnew=d*Q*E;
     Y=Y.map((y,g)=>{const [i,j,k]=G[g];return k===t?BigInt(sigma[g])*K**d*E-Q*margin(p[i],p[j]):y*(Dnew/D);});D=Dnew;
     if(Y.some(x=>2n*abs(x)>D))throw Error("gate value");
   }
   const a=build(D,Y);
   for(let g=0;g<G.length;g++){const [i,j,t]=G[g];if(Q*margin(power(a[i],t),power(a[j],t))!==BigInt(sigma[g])*(2n*K*D)**BigInt(2*t))throw Error("schedule");}
 }
 return {comparisons,verified:schedules.length*G.length};
}
console.log(check(3,2,[[1,-1,1,-1,0,0],[0,0,1,1,0,-1],[-1,1,0,0,-1,1]]));
console.log(check(2,3,[[0,1,-1],[1,-1,0]]));
```
