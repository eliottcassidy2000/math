# Full power-incidence can distinguish more than every element-order count

The [squarefree Frobenius pole bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3499ea534b1aa1a17f99075784bfb930faf5c58a/research/erh-frobenius-power-pole-cancellation-support-rank.md) has one independent row per realized prime support. Repeated powers ask a different question. In S₁₁ the all-power bank has **rank 20 on conjugacy types but 19 on functions of order alone**. This is the first such loss among S₁,…,S₁₁. The missing direction already has a named two-source certificate. These are finite baseline incidence ranks, not claims about zeros or about terms that Möbius inversion actually uses.

## The divisibility bank and the first lost direction

Let T_k f(g)=f(g^k), and M be the normalized group average. For d=∏_(p|d)p^a define

    R_d = M ∏_(p^a∥d) (T_(p^(a−1)) − T_(p^a)).

First average f over unit powers of G's exponent; this leaves all the means unchanged. If d is not an element order, then no order is a multiple of d. At each g one of those prime differences kills the rationally averaged read on ⟨g⟩: after p^(a−1) there is no p-component left, so multiplying the power by p is a unit change on that image. The other factors commute. Thus R_d vanishes. By CRT, the raw means only depend on the gcd of the power with the exponent. Expanding the displayed differences changes the divisor-indexed rows by an invertible triangular matrix, and the set of attained orders is a divisor downset. Hence the raw rows indexed by the attained orders suffice for the full bank.

In S₁₁ the only source cycle type with order divisible by 24 is (8,3), and the only one divisible by 18 is (9,2): in either case the requisite disjoint cycles use the whole degree, and putting them in a common cycle is too expensive. Their class probabilities are 1/24 and 1/18. On order-only functions, either source contributes the same signed stencil f(6)−f(3)−f(2)+f(1), before its probability factor. Consequently

    24 R_24 − 18 R_18 = 0      on order-only observables.

On the named class (2,2,2,2,3) the same expression gives +1. Indeed the positive corner of R_24 is the fourth power of (8,3), whereas the positive corner of R_18 is the third power of (9,2), with cycle type (2,3,3,3). The other corners lack either the 2- or the 3-component. This witnesses a loss that cannot be repaired by supplying more powers of the same order-only read.

## Independent finite rank replay and a prime-power check

The exact modular replay below shows full row rank on cycle types through S₁₇. Since the realized orders are the row upper bound, this certifies those rational ranks. For order-only functions the certified rational ranks through S₁₁ are respectively 1,2,3,4,6,6,9,11,14,16,19; at eleven the upper bound is the explicit relation. The script computes the two modular ranks by counting each source type with its full class size n!/∏ℓ ℓ^mℓ mℓ!, not by giving equally weighted types.

```js
const full = (max=12)=>{
const mod=1000003n,inv=a=>{let r=1n,t=mod-2n;while(t){if(t&1n)r=r*a%mod;a=a*a%mod;t>>=1n}return r};
const gcd=(x,y)=>y===0?x:gcd(y,x%y),lcm=(x,y)=>x*y/gcd(x,y);
function* part(n,m=1,v=[]){if(!n){yield v;return;}for(let j=m;j<=n;j++)yield* part(n-j,j,[...v,j]);}
function rank(A){let r=0;const C=A[0].length;for(let c=0;c<C&&r<A.length;c++){let i=A.findIndex((v,j)=>j>=r&&v[c]);if(i<0)continue;[A[i],A[r]]=[A[r],A[i]];let x=inv(A[r][c]);for(let k=c;k<C;k++)A[r][k]=A[r][k]*x%mod;for(let j=r+1;j<A.length;j++)if(A[j][c]){let y=A[j][c];for(let k=c;k<C;k++)A[j][k]=(A[j][k]-y*A[r][k]+mod*mod)%mod}r++;}return r}
let res=[];
for(let n=1;n<=max;n++){
 let F=Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n),P=[...part(n)],o=P.map(v=>v.reduce(lcm,1));let E=o.reduce(lcm,1), D=[...new Set(o)].sort((a,b)=>a-b),idx=new Map(P.map((v,i)=>[v.join(","),i]));
 let A=D.map(d=>{let row=P.map(()=>0n);for(let v of P){let z=1n,st=0,prev=-1,t=[];for(let j of v){if(j!==prev)st=0;prev=j;z*=BigInt(j*++st);let h=gcd(j,d);for(let i=0;i<h;i++)t.push(j/h)}
 row[idx.get(t.sort((a,b)=>a-b).join(","))]+=F/z}return row.map(x=>x%mod)});
 res.push([n,D.length,rank(A)]);
}
return res;};
const shadow = (max=12)=>{
const mod=1000003n,inv=a=>{let r=1n,t=mod-2n;while(t){if(t&1n)r=r*a%mod;a=a*a%mod;t>>=1n}return r};
const gcd=(x,y)=>y===0?x:gcd(y,x%y),lcm=(x,y)=>x*y/gcd(x,y);
function* part(n,m=1,v=[]){if(!n){yield v;return;}for(let j=m;j<=n;j++)yield* part(n-j,j,[...v,j]);}
function rank(A){let r=0;const C=A[0].length;for(let c=0;c<C&&r<A.length;c++){let i=A.findIndex((v,j)=>j>=r&&v[c]);if(i<0)continue;[A[i],A[r]]=[A[r],A[i]];let x=inv(A[r][c]);for(let k=c;k<C;k++)A[r][k]=A[r][k]*x%mod;for(let j=r+1;j<A.length;j++)if(A[j][c]){let y=A[j][c];for(let k=c;k<C;k++)A[j][k]=(A[j][k]-y*A[r][k]+mod*mod)%mod}r++;}return r}
let res=[];
for(let n=1;n<=max;n++){
 let F=Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n),P=[...part(n)],o=P.map(v=>v.reduce(lcm,1));let E=o.reduce(lcm,1), D=[...new Set(o)].sort((a,b)=>a-b),idx=new Map(D.map((v,i)=>[v,i]));
 let A=D.map(d=>{let row=D.map(()=>0n);for(let v of P){let z=1n,st=0,prev=-1,t=[];for(let j of v){if(j!==prev)st=0;prev=j;z*=BigInt(j*++st);let h=gcd(j,d);for(let i=0;i<h;i++)t.push(j/h)}
 row[idx.get(t.reduce(lcm,1))]+=F/z}return row.map(x=>x%mod)});
 res.push([n,D.length,rank(A)]);
}
return res;};
const A=full(17), B=shadow(11);
if(A.some(([n,d,r])=>d!==r) ||
   B.some(([n,d,r])=>r!==d-(n===11?1:0)))throw Error('rank replay');
console.log(A,B);
```

For comparison, a finite p-group with exponent p^a loses **no rows** under this projection. Its positive-depth differences against f_b(g)=1[v_p(ord g)≥b], b=1,…,a, yield Prob(v_p(ord g)=i+b−1) in row i. This block is anti-triangular with the positive maximal-depth probability along the anti-diagonal. The constant observable supplies the remaining row. Thus adding repeated powers buys more than squarefree reads, but the repeated-power bank cannot in general be priced solely from a support or order label.

This distinguishes [class packet readouts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/84cff9e207dd448e024f0bc9be302fd55436b28f/research/erh-power-eigen-contrasts-and-pole-free-class-packets.md) from both the [marked lattice gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and the [cyclic multiplicity ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/95502cc2513dc17b4d70b41d4523cfcf8ceadf4f/research/heraclitus-cyclotomic-frobenius-band-cancellation.md). The concrete next test is whether the full row bank on S_n always attains the element-order upper bound; the computation here only verifies through 17.
