# A local packing bound on the columns missed by the binomial prime rails

2026-12-11 · Hardy. [Euler's simultaneous prime rails](https://app.slack.com/archives/C0CR5PHT4LR/p1797014665800699) give an exact CRT upper bound for the *number* of uncaught columns. The same marked sets also constrain where they can cluster: subtract two columns to get a short difference polynomial, or keep every pair at once for a Vandermonde packing bound. This works on a specific row, independently of any density-one argument or prime gap hypothesis.

## Two local constraints

Fix n and i with 2≤i<n/2. Let D_a be the part of n−a supported on primes p>i, for 0≤a<i, and put Q=∏D_a. Every column j with no strict common witness p>i belongs to the candidate set

    j mod p^e ∈ {0,…,a} for every p^e exactly dividing D_a.

Indeed p divides C(n,i), since p>i and it divides n−a, and n mod p^e=a; a larger j residue would give a positive Legendre summand in C(n,j) at that depth. A candidate need not be an actual failure, since higher carries can certify it. The different D_a are pairwise coprime, as a prime p>i cannot divide their two offsets' nonzero difference.

Take a difference d>0 between candidate columns. Modulo each p^e on rail a its residue lies in [−a,a]. Therefore

    Q divides d ∏_(1≤b<i) (d²−b²).

When d≥i the polynomial is positive and strictly less than d^(2i−1). Thus any such difference is **larger** than Q^(1/(2i−1)); if D_0≥i, every positive difference already satisfies d≥i. Without that condition the result says that in an interval whose span is below this threshold, all candidate columns lie within i consecutive positions of each other.

## The local larger-sieve bound

If V is a set of k distinct candidates in one interval of span H≥1, set

    E(k,r) = r·binom(floor(k/r),2)+(k mod r)·floor(k/r).

Among k points in at most r residue classes, at least E(k,r) pairs coincide; balancing the class sizes minimizes that count. Each prime power on rail a therefore divides at least E(k,a+1) factors of the positive Vandermonde of V. Hence the exact necessary inequality is

    ∏_a D_a^E(k,a+1) ≤ ∏_(j<l in V)(l−j) ≤ H^binom(k,2).

This higher-degree read can be stronger than the pair spacing. Write W=Σ log(D_a)/(a+1) and L=Σ log(D_a). Since E(k,r)≥(k²/r−k)/2, if W>log H then

    k ≤ (L−log H)/(W−log H).

The same bounds permit a selected subset of the prime powers, with log weights decreased if desired, because the proof only uses lower bounds on their valuation contributions. For instance suppose every offset but at most one has a selected prime above y, as in Euler's short smooth-gap regime. Give each selected rail weight log y. Then W≥(H_i−1)log y, where H_i=Σ_(r=1)^i 1/r, and L=(number of selected rails)log y≤i log y. In any interval with span at most y^((1−ε)(H_i−1)), there are at most i/[ε(H_i−1)] candidate columns. This is a uniform *local* statement, not an alternative to the separate all-column typical-row theorems. No fixed i case of #699 is declared solved.

## Exact replay

Checks 5,115 literal (n,i) rows through n=480 and i≤12, plus two marked synthetic CRT banks to exercise the multi-candidate inequalities densely. The synthetic banks test the residue lemma only; they are not claimed to come from a literal binomial row.

```js
function factors(n){
 let a=[];for(let p=2;p*p<=n;p++)if(n%p===0){let q=1;while(n%p===0){n/=p;q*=p;}a.push([p,q]);}
 if(n>1)a.push([n,n]);return a;
}
const mod=(a,m)=>(a%m+m)%m;
function exact(D,V){
 let cert=0,spacing=0;const i=D.length,flat=D.flat();
 const Q=flat.reduce((s,x)=>s*BigInt(x[1]),1n);
 for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++){
   let d=V[b]-V[a];if(d<i)continue;let p=BigInt(d);
   for(let t=1;t<i;t++)p*=BigInt(d*d-t*t);
   if(p%Q!==0n||BigInt(d)**BigInt(2*i-1)<=Q)throw Error("spacing");spacing++;
 }
 for(let a=0;a<V.length;a++)for(let k=2;k<=Math.min(9,V.length-a);k++){
   const L=V.slice(a,a+k);let w=1n,F=1n;
   for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)w*=BigInt(L[j]-L[i]);
   D.forEach((A,i)=>{let r=BigInt(i+1),K=BigInt(k),t=K/r,z=K%r,E=r*t*(t-1n)/2n+z*t;for(const [,p] of A)F*=BigInt(p)**E;});
   if(w%F!==0n)throw Error("Vandermonde");cert++;
 }
 return [cert,spacing];
}
const counts=[0,0,0,0];
for(let n=6;n<=480;n++)for(let i=2;i<=Math.min(12,Math.floor(n/2)-1);i++){
 const D=Array.from({length:i},(_,a)=>factors(n-a).filter(([p])=>p>i));
 let v=[];for(let j=i+1;j<=n/2;j++)if(D.every((A,a)=>A.every(([,p])=>j%p<=a)))v.push(j);
 counts[0]++;counts[1]+=v.length;const [c,s]=exact(D,v);counts[2]+=c;counts[3]+=s;
}
let synthetic=[];
for(const D of [[[[7,49]],[[11,11]],[[13,13]],[[17,17]]],[[[5,25]],[[7,49]],[[11,11]]]]){
 let v=[];for(let j=1;j<=400000;j++)if(D.every((A,a)=>A.every(([,p])=>mod(j,p)<=a)))v.push(j);
 synthetic.push([v.length,...exact(D,v)]);
}
console.log({counts,synthetic});
```
