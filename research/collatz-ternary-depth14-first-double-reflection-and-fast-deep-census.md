# Two Pell rows really can hide the same depth-14 ternary pair

Yes: at depth 14, primes **334281703411** and **1372415558923** simultaneously reflect a pair of distinct addresses in the lane e≡1 mod 3. Their square periods are 167140851705 and 686207779461, with gcd exactly 4782969=3^14. Both centers reduce to **4671776** modulo that gcd, and both periods are odd. In the ordered list of strong rows at depth 14, the second prime is the **11,905th**; this is the first collision in the projected lane-center marks. Since the gcd is exactly the target modulus, this first projected collision is also a genuine compatible pair of full center congruences. It does not occur near the first few fault-tolerant cutoffs.

## Why this is a real shared pair

The [center-clique criterion](https://github.com/eliottcassidy2000/math/blob/cf611ff103ca49349d0c465aa75bb0117611e02a/research/collatz-pell-ternary-mark-robust-cutoff-table-to-depth13.md) demands one common exponent sum, not two independently satisfiable local reflections. Here CRT supplies a sum S at the two full centers. Both centers are 2 mod 3. Take Δ=3^13, or any multiple of 3^13 coprime to 3 after division by 3^13, and choose the parity of S to match Δ (both periods are odd). Then e=(S−Δ)/2, f=(S+Δ)/2 belong to the initial lane, can both be made positive, and differ modulo 3^14. Their reports agree at both primes. Δ may also be made a multiple of every weaker-row clock up to that cutoff. The calculation concerns the linked square observables, not a new width-84 exclusion.

## Early rows through depth 21

At every depth 14–21 the first 30 strong rows have distinct lane-visible centers modulo 3^a. There are therefore no double reflections in those prefixes. The first five sharp prime cutoffs for wrong-report counts t=1,…,5 are:

| Depth | t=1 | t=2 | t=3 | t=4 | t=5 |
|---:|---:|---:|---:|---:|---:|
| 14 | 573956281 | 1492286329 | 1693171027 | 1961017291 | 2219297617 |
| 15 | 1492286329 | 2582803259 | 2955874841 | 3070666099 | 3415039867 |
| 16 | 3788111449 | 6973568801 | 10675586809 | 11106054019 | 15496819561 |
| 17 | 10847773691 | 15496819561 | 17563062169 | 22470388363 | 24536630969 |
| 18 | 15496819561 | 23245229339 | 34867844009 | 44940776723 | 60437596283 |
| 19 | 60437596283 | 134822330171 | 190610880587 | 204558018193 | 251048476873 |
| 20 | 181312788851 | 285916320881 | 313810596091 | 516044091347 | 704330449001 |
| 21 | 585779779369 | 836828256241 | 1422608035609 | 2071149934193 | 2991661016059 |

For each prefix the exact distance is the number of strong rows minus one if a reflection is visible and minus zero otherwise: the replay checks that every lane-visible center is either on an odd clock or is even on an even clock, so a common difference divisible by every weak period realizes one reflected agreement. Otherwise all strong rows distinguish any competing target addresses. This is the finite-prefix lower bound even when every weaker prime is used.

## Faster exact projected centers

Let V=49+20√6, R=(73−28√6)/25 modulo p, and let d=ord(V). The norm-one group at p≥7 is cyclic, so the full center exists iff R^d=1. After that test, project both V and R by exponent d/3^a. The projected generator has exact order 3^a. Reading the base-three digits of the discrete log requires only comparisons with the three cube roots of unity: after subtracting the low j known digits, raise to 3^(a−j−1) to read digit j. This obtains the whole shared target-modulus center without enumerating the orbit or storing a square-root-size table. Only when a projected pair collides does one need the remaining shared clock factors; in this example the two full clocks have no further shared factor. This is the [residue-precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) principle that the required common coordinate can be tested before the full lifts are priced.

## Replay

The primality test uses the deterministic seven-base Miller–Rabin test in its 64-bit range (all candidates here are below 2^64); the two witness primes can also be checked directly by trial division. The period is stripped prime by prime from the half norm-one order; all ring operations use integers.

```js

function isP(n){
 if(n<2n)return false;
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===p)return true;if(n%p===0n)return false;}
 const pow=(a,e)=>{let r=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r;};let v=n-1n,s=0;while(!(v&1n)){v>>=1n;s++;}
 for(const a0 of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){const a=a0%n;if(!a)continue;let z=pow(a,v);if(z===1n||z===n-1n)continue;let k=1;for(;k<s;k++){z=z*z%n;if(z===n-1n)break;}if(k===s)return false;}return true;
}
function probe(P,sign,m,k){
 const mod=x=>(x%P+P)%P;
 const mul=([x,y],[a,b])=>[mod(x*a+6n*y*b),mod(x*b+y*a)];
 const pow=(x,n)=>{let y=[1n,0n];for(;n;n>>=1n,x=mul(x,x))if(n&1n)y=mul(y,x);return y;};
 const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],one=[1n,0n],V=[49n,20n];
 if(pow([6n,0n],(P-1n)/2n)[0] !== (sign>0?1n:P-1n))return;
 let d=(P-BigInt(sign))/2n, fac=[3n], j=BigInt(k);for(let q=2n;q*q<=j;q++)if(j%q===0n){fac.push(q);while(j%q===0n)j/=q;}if(j>1n)fac.push(j);
 for(const q of fac)while(d%q===0n&&eq(pow(V,d/q),one))d/=q;
 if(d%m)return;
 const R=[mod(73n*pow([25n,0n],P-2n)[0]),mod(-28n*pow([25n,0n],P-2n)[0])];
 if(!eq(pow(R,d),one))return [P,d,null,null];
 const g=pow(V,d/m),r=pow(R,d/m),omega=pow(g,m/3n),omega2=mul(omega,omega);
 let c=0n,f=1n;
 for(let e=m/3n;e;e/=3n,f*=3n){
  const z=pow(mul(r,pow(g,(m-c)%m)),e);
  c+=f*(eq(z,one)?0n:eq(z,omega)?1n:eq(z,omega2)?2n:(()=>{throw Error("log")})());
 }
 const even=d%2n===1n||eq(pow(R,d/2n),one);
 return [P,d,c,even];
}
function take(a,N){const m=3n**BigInt(a),rows=[];
 for(let k=1;k<=20000;k++)for(const s of [-1,1]){
  const p=2n*m*BigInt(k)+BigInt(s);if(!isP(p))continue;
  const row=probe(p,s,m,k);if(row)rows.push(row);if(rows.length===N)return rows;
 }throw Error("too few");
}

for(let a=14;a<=21;a++){
 const rows=take(a,30),c=rows.filter(r=>r[2]!==null&&r[2]%3n===2n);
 if(new Set(c.map(r=>r[2])).size!==c.length||c.some(r=>!r[3]))throw Error("early prefix");
 const cuts=[];
 for(let t=1;t<=5;t++){
  const i=rows.findIndex((_,i)=>i+1-(rows.slice(0,i+1).some(r=>r[2]!==null&&r[2]%3n===2n)?1:0)>=2*t+1);
  cuts.push(rows[i][0].toString());
 }
 console.log(a,cuts);
}
const m=3n**14n, seen=new Map();let rows=0;
search: for(let k=1;k<=143469;k++)for(const s of [-1,1]){
 const p=2n*m*BigInt(k)+BigInt(s);if(!isP(p))continue;
 const r=probe(p,s,m,k);if(!r)continue;rows++;
 if(r[2]===null||r[2]%3n!==2n)continue;
 if(seen.has(r[2])){
  const a=seen.get(r[2]);
  if(rows!==11905||a[0]!==334281703411n||p!==1372415558923n||r[2]!==4671776n)
    throw Error("unexpected first collision");
  console.log(rows,a,r);break search;
 }
 seen.set(r[2],r);
}
```
