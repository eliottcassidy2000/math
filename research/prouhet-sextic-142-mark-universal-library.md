# Sextic universal switches: 348 shared slots or 362 disjoint writable slots

The optimum mark budget is 142 by [Riemann's degree-six construction and parity proof](https://github.com/eliottcassidy2000/math/blob/2cf3c73f7099eb85245e7375d1e889fd118c723d/research/riemann-prouhet-sharp-sixth-moment-142-mark-library.md). At that mark budget the following constructions reduce the shared window from 380 to **348**, or give a **362-slot** window with *disjoint writable supports*. These are upper bounds on width, not claims of width optimality.

Use Gloden's signed reflect-and-translate switch P(z), with exponents 51±a, a in {-50,-38,-13,-7,24,33,51}, as in the [table of ideal equal-power sums](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3). Verify its first six moments directly; Q=P/(1−z)^7. Choose the parity switch as the product of (1−z^s) with steps:

| layout | steps | small-switch translation |
|---|---|---:|
| 348 shared | 1,23,41,43,47,53,139 | 0 |
| 362 disjoint | 1,23,31,41,47,103,107 | 259 |

Both lists have 128 distinct subset sums, hence 128 signed unit marks. Their maximum indices are 347 and 353, respectively. In the second list none of the 14 small-switch positions shifted by 259 is a subset sum, and the last shifted position is 361. The replay also checks that no earlier nonnegative shift works for this step list.

For prime step s>1 the divided factor is Φ_s(b). The following exact norms of Q in Z[z]/Φ_s give a universal arithmetic certificate:

| s | norm | residue of the prime factor mod s |
|---:|---:|---:|
| 23 | 1 | |
| 31 | 61² | 30 |
| 41 | 409² | 40 |
| 43 | 1 | |
| 47 | 563² | 46 |
| 53 | 23⁴ | 23 |
| 103 | 7454933² | 102 |
| 107 | 166295119² | 106 |
| 139 | 22467568297² | 138 |

A common prime divisor of the jumps normalized by (b−1)^7 must divide one of these norms. If it divides Φ_s(b), it must either be s or be 1 mod s, since b has order s unless b≡1; neither condition holds. In particular the proof does not require the bad residue to be −1. For s=53 the norm prime 23 actually has order 4 modulo 53 (23²≡−1), rather than 2. The 259-place translation introduces only a power of b; every geometric-sum factor is 1 modulo b.

A negative control: s=29 gives norm 59², and b=22 modulo 59 really is a common root. Thus simply allowing all nonunit resultants fails. It is the absence of degree-one witnesses, not the small size of the norm, that permits the tighter layouts. These are finite integer-switching statements and supply no prime-weighted cancellation.

## Exact replay
```js
const A=[-50,-38,-13,-7,24,33,51], S=[1,23,41,43,47,53,139], D=[1,23,31,41,47,103,107];
const P=Array(103).fill(0n); for(const a of A){P[51+a]++;P[51-a]--;}
function ok(b){if(!b)throw Error("certificate failed");}
for(let k=0;k<=6;k++)
  ok(A.reduce((v,a)=>v+BigInt(51+a)**BigInt(k)-BigInt(51-a)**BigInt(k),0n)===0n);
let R=P;
for(let i=0;i<7;i++){
  let c=0n; const Q=R.slice(0,-1).map(v=>c+=v);
  ok(c+R.at(-1)===0n); R=Q;
}
function det(M){
  let last=1n, sign=1n, n=M.length;
  for(let j=0;j<n-1;j++){
    let k=j;while(k<n&&!M[k][j])k++;if(k===n)return 0n;
    if(k!==j){[M[j],M[k]]=[M[k],M[j]];sign=-sign;}
    let t=M[j][j];
    for(let a=j+1;a<n;a++){
      for(let b=j+1;b<n;b++){
        let z=t*M[a][b]-M[a][j]*M[j][b];ok(z%last===0n);M[a][b]=z/last;
      }
      M[a][j]=0n;
    }
    last=t;
  }
  return sign*M[n-1][n-1];
}
function norm(q){
  let v=Array(q).fill(0n);R.forEach((a,i)=>v[i%q]+=a);
  return det(Array.from({length:q-1},(_,i)=>Array.from({length:q-1},(_,j)=>
    v[(q+i-j)%q]-v[(2*q-1-j)%q])));
}
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
for(const [q,p,e] of [[23,1,1],[41,409,2],[43,1,1],[47,563,2],[53,23,4],[139,22467568297,2],[31,61,2],[103,7454933,2],[107,166295119,2]]) {
  ok(prime(q)&&norm(q)===BigInt(p)**BigInt(e));
  if(p>1)ok(prime(p)&&p!==q&&p%q!==1);
}
function support(L){let out=[0];for(const s of L)out.push(...out.map(t=>t+s));ok(out.length===128&&new Set(out).size===128);return new Set(out);}
ok(Math.max(...support(S))===347);
const T=support(D);ok(Math.max(...T)===353);
ok(P.every((v,i)=>!v||!T.has(i+259)));
for(let j=0;j<259;j++)ok(P.some((v,i)=>v&&T.has(i+j)));
function evalpoly(r,b){let x=0n;for(let i=r.length-1;i>=0;i--)x=x*b+r[i];return x;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
for(let b=2n;b<=500n;b++){
 for(const [L,t] of [[S,0n],[D,259n]]){
   const prod=L.reduce((v,s)=>v*((b**BigInt(s)-1n)/(b-1n)),1n);
   ok(gcd(b**t*evalpoly(R,b),prod)===1n);
 }
}
ok(norm(29)===59n**2n&&evalpoly(R,22n)%59n===0n&&(22n**29n-1n)%59n===0n);
```
