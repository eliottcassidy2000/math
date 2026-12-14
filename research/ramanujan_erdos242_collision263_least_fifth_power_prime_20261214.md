# Exact least prime for the invisible pure fifth-power cofactor at 263

The [eighteen-shape table and least (3,2) witness](https://github.com/eliottcassidy2000/math/commit/e898bf397a0eccae103986997a3a91e4e290108a) leave one other nonlinear shape to minimize. In the hard shared-minus phase at ports 131 and 263, with companion denominator X=786q^5 and q prime, the least prime input whose **263 row has exactly three representations** is
```
q=541831
P=146825599153870334510261754666481.
```
The witness and its original Lucas certificate are [Shannon's](https://github.com/eliottcassidy2000/math/commit/a2c78304eba3ced5f7a3eb6b5b6f5cfd971563e); the new result is minimality, with deterministic compositeness certificates for every smaller candidate. The [joint paired-count result](https://github.com/eliottcassidy2000/math/commit/31607412664ad8fa157c175adba6554adba482be) is a different scope: we minimize the companion three-count without requiring the parent count to be one.

Write U=q^5. The hard input phase gives U≡26 mod 35, and P≡−1 mod 263 gives U≡22 mod 263. The phase P≡−1 mod 131 is automatic from P=3144U−263. Raising to the fifth power is a bijection on the units modulo 35 and modulo 263, since gcd(5,12)=gcd(5,262)=1. Thus the phase gives exactly the single CRT class **q≡7941 mod 9205**. In increasing order all primes q in that class through 541831 are 99991,136811,320911,468191,486601,541831. The first five inputs are composite: for each, 2^(P−1) mod P differs from 1 (the replay prints the exact residues). This is a Fermat compositeness certificate, not a probable-prime inference. It excludes all five even before testing their signed boxes. For the endpoint the replay verifies the full recursive Lucas certificate and independently gets six directed ratios in the centered box, hence three unordered representations. Since P is strictly increasing in q, the finite exclusion proves the minimum.

Together with the exact (3,2) minimum this closes the least-companion-witness question for both nonlinear shapes. It says nothing about infinitely many prime values of either polynomial or about other denominator choices for a given input.

```js
const rows=[
 ["146825599153870334510261754666481",22,[[2,4],[3,2],[5,1],[7,1],[31,1],[8689,1],[34693,1],["3117438525449575751",1]]],
 ["3117438525449575751",7,[[2,1],[5,3],["12469754101798303",1]]],
 ["12469754101798303",3,[[2,1],[3,1],[17,1],[375481,1],[325589021,1]]],
 ["325589021",3,[[2,2],[5,1],[79,1],[206069,1]]]
];
const pw=(a,k,n)=>{let z=1n;for(a=(a%n+n)%n;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;};
const gcd=(a,b)=>b===0n?(a>=0n?a:-a):gcd(b,a%b);
const sm=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true;};
const proven=new Set();
for(const [s,b,F] of [...rows].reverse()){
 const n=BigInt(s),a=BigInt(b);
 const prod=F.reduce((z,[q,k])=>z*BigInt(q)**BigInt(k),1n);
 if(prod!==n-1n||pw(a,n-1n,n)!==1n||F.some(([q])=>{
   const D=BigInt(q);return !((proven.has(String(D))||sm(D))&&gcd(pw(a,(n-1n)/D,n)-1n,n)===1n);
 }))throw Error(s);
 proven.add(s);
}
const mod=9205n,R=[];
for(let q=0n;q<mod;q++)if(pw(q,5n,35n)===26n&&pw(q,5n,263n)===22n)R.push(q);
if(R.length!==1||R[0]!==7941n)throw Error("phase");
const out=[];
for(let q=R[0];q<=541831n;q+=mod)if(sm(q)){
 const P=3144n*q**5n-263n,b=pw(2n,P-1n,P);out.push([Number(q),String(b)]);
 if(q<541831n&&b===1n)throw Error("unexcluded candidate");
 if(q===541831n&&(!proven.has(String(P))||P%840n!==1n||P%131n!==130n||P%263n!==262n))throw Error("witness");
}
const q=541831n, P=3144n*q**5n-263n;
let hits=0;
for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++)for(let d=-1;d<=1;d++)for(let e=-5;e<=5;e++){
 const v=[P,2n,3n,131n,q],u=[a,b,c,d,e];
 if(v.reduce((s,x,i)=>s*pw(x,BigInt((u[i]+262)%262),263n)%263n,1n)===262n)hits++;
}
if(hits!==6||String(out.map(x=>x[0]))!=="99991,136811,320911,468191,486601,541831")throw Error("count");
console.log({out,hits});

```
