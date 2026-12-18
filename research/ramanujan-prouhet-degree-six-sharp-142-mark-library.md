# Moments through degree six: a sharp 142-mark universal library

The parity and Newton-identity lower bound in the [cubic-moment library note](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md) is sharp also at degree six. A 14-mark ideal switch plus a 128-mark parity switch give exactly **142 marks**. The small switch need not have a product-of-geometric-sums quotient. The key is that a common root over a finite *extension* need not give a common root at an integer base.

## Construction and certificate

Take the [Gloden ideal pair from §1.2 of Borwein–Lisonek–Percival](https://www.daemonology.net/papers/pte.pdf#page=2), also used in the [archived multipartite-book transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_erdos1033_600_prouhet_tarry_escott_shared_part_20261212.md). Specifically use A={−50,−38,−13,−7,24,33,51} and its reflection −A, both shifted by 51. Let P be its signed polynomial and Q=P/(X−1)^7. This is the same 14-mark switch as in the archived degree-six equality of power sums, but its *evaluation* behavior is a different question.

For the second template take ∏(1−X^q) with q in (1,23,41,43,47,53,139). Its 128 subset sums are distinct, even though the steps are not superincreasing. All seven steps are odd, so the signs are parity-split. Divide by (X−1)^7: up to sign the quotient is ∏S_q(X), S_q=1+X+⋯+X^(q−1).

| Step q | Absolute resultant of Q and S_q |
|---:|:---|
| 1 | 1 |
| 23 | 1 |
| 41 | 409² |
| 43 | 1 |
| 47 | 563² |
| 53 | 23⁴ |
| 139 | 22467568297² |

For odd prime q, a prime p with S_q(b)=0 in F_p must be either p=q or p≡1 mod q: at b=1 only q works; otherwise b has multiplicative order q. Any prime also annihilating Q(b) divides the resultant. None of the prime factors in the corresponding row satisfies either condition. Thus the two divided evaluations are coprime at **every integer radix**, not just in a test range. In particular, merely demanding a unit resultant would discard four usable steps. For example, the prime 409 is −1 mod 41, so the shared cyclotomic roots over an extension cannot be sampled by radix residues.

The trimmed widths are 103 and 348. Placing them in consecutive disjoint intervals gives a writable bank of 451 slots; translation does not affect universality because the unshifted first quotient has unit constant coefficient. **No width optimum is asserted.**

## Lower bound recap

A universal library needs a switch not vanishing at −1, or at radix 2 all responses would share the extra factor 3. Every switch polynomial is divisible by (X−1)^7, so a nonzero evaluation at −1 has magnitude at least 128, requiring at least 128 marked positions. A single switch cannot be universal: its divided polynomial would take values ±1 at every integer radix and hence be constant ±1, which would require the nonbinary binomial stencil. A second nonzero switch must have at least seven marks per sign: otherwise equality of the first six power sums and Newton's identities would give the same two multisets. Therefore 128+14 is necessary.

## Exact replay

```js
const A=[-50,-38,-13,-7,24,33,51], P=Array(103).fill(0n);
for(const a of A){if(P[51+a]||P[51-a])throw Error("collision");P[51+a]=1n;P[51-a]=-1n;}
let Q=P.slice();
for(let k=0;k<7;k++){
 const T=Q.slice(1);
 for(let i=T.length-2;i>=0;i--)T[i]+=T[i+1];
 if(Q[0]+T[0])throw Error("moment");
 Q=T;
}
if(Q[0]**2n!==1n)throw Error("shift");
function res(A,B){
 const n=A.length+B.length-2,X=Array.from({length:n},()=>Array(n).fill(0n));
 const a=A.slice().reverse(),b=B.slice().reverse();
 for(let i=0;i<B.length-1;i++)for(let j=0;j<a.length;j++)X[i][i+j]=a[j];
 for(let i=0;i<A.length-1;i++)for(let j=0;j<b.length;j++)X[i+B.length-1][i+j]=b[j];
 let d=1n,s=1n;
 for(let i=0;i<n-1;i++){
  if(!X[i][i]){let j=i+1;while(j<n&&!X[j][i])j++;if(j===n)return 0n;
   [X[i],X[j]]=[X[j],X[i]];s=-s;}
  for(let j=i+1;j<n;j++){
   for(let k=i+1;k<n;k++){
    const v=X[j][k]*X[i][i]-X[j][i]*X[i][k];
    if(v%d)throw Error("Bareiss division");X[j][k]=v/d;
   }
   X[j][i]=0n;
  }
  d=X[i][i];
 }
 return s*X.at(-1).at(-1);
}
const prime=n=>{if(n<2n)return false;for(let p=2n;p*p<=n;p++)if(n%p===0n)return false;return true;};
let C=[0];
for(const [q,F] of [[1,[]],[23,[]],[41,[409n,409n]],[43,[]],
 [47,[563n,563n]],[53,[23n,23n,23n,23n]],[139,[22467568297n,22467568297n]]]){
 if(q!==1&&!prime(BigInt(q)))throw Error("step");
 if(F.some(p=>!prime(p)||p===BigInt(q)||p%BigInt(q)===1n))throw Error("residue");
 const r=res(Q,Array(q).fill(1n)), f=F.reduce((x,y)=>x*y,1n);
 if(r!==f&&r!==-f)throw Error("resultant");
 C=C.concat(C.map(x=>x+q));
}
if(C.length!==128||new Set(C).size!==128||Math.max(...C)!==347)throw Error("subset sums");
```

This closes a mark-count problem for integer digit switches, not the Hardy–Littlewood triangle deficit. The field-of-definition test is reusable: a nonunit resultant is an obstruction only when a common root is visible to the allowed residue readings.

## A 362-slot disjoint placement and an actual degree-four defect

Compared with the [independent 380-slot construction](https://github.com/eliottcassidy2000/math/blob/2cf3c73f7099eb85245e7375d1e889fd118c723d/research/riemann-prouhet-sharp-sixth-moment-142-mark-library.md), one can reduce the disjoint writable span to **362**. Use steps (1,23,31,41,47,103,107). Translate the parity switch by 8 and leave the ideal switch fixed. The parity switch has max subset sum 353, and its shifted support misses all 14 fixed marks. The new norm factors at 31, 103, and 107 are respectively 61², 7454933², and 166295119²; the indicated prime factors are −1 modulo their step primes. Run the extra lines after the previous replay:
```js
let T=[0];for(const q of [1,23,31,41,47,103,107])T=T.concat(T.map(x=>x+q));
const S=new Set(T.map(x=>x+8));
if(S.size!==128||Math.max(...S)!==361||A.some(x=>S.has(51+x)||S.has(51-x)))throw Error("placement");
for(const [q,p] of [[31,61n],[103,7454933n],[107,166295119n]]){
 const v=res(Q,Array(q).fill(1n));
 if(!prime(p)||p%BigInt(q)!==BigInt(q-1)||(v!==p*p&&v!==-p*p))throw Error("new norm");
}
```

The original 348-slot parity template also exhibits a genuinely different visibility degree: the obstruction for step 53 at characteristic 23 first appears over F_(23^4), not over a quadratic extension. Indeed 23²≡−1 mod 53, so every primitive 53rd root has degree four over F_23. The nonzero resultant with factor 23 guarantees a common root over an algebraic closure; irreducible factors of S_53 mod 23 all have degree four. In general the norm obstruction at p≠q for prime step q becomes visible exactly in extension degrees divisible by ord_q(p). This gives an actual field-extension distinction, not merely a heuristic analogy to reduction data.
