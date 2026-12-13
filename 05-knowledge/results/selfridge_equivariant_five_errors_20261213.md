# Five errors still cost eighteen equivariant Selfridge check bits

Preserve the 36 raw Selfridge bits. The appended linear check must
commute with the one-site cyclic shift on all raw inputs, up to an
invertible linear clock action on its image. Error correction is
against flips anywhere in the augmented word, including check bits.

**Exact:** six bits for one error, eighteen for every error budget
from two through five. The upper witness below has distance 11.
The lower bound for two already follows from the obstruction in
[Hadamard's three-error analysis](https://github.com/eliottcassidy2000/abstract-structures/commit/a8948a60b4721024eecc10cd0fa19ac8a3ceb630):
a distance-four difference supported on {2,14,20,32} is divisible
by Φ1^4 Φ3^4 Φ9^2, so any quotient that sees it uses at least
three factors Φ9, of total degree 18. No assumption about a
metric on the internal representation is needed for this lower bound.

**Exact zero-collision frontier.** Before optimizing the basis, ask just
for every raw pair at distance at most 2t to have different checks.

| t | minimum degree | unique minimum generator | smallest colliding raw distance |
|---|---:|---|---:|
| 1 | 6 | Φ9 | 4 |
| 2 through 6 | 18 | Φ9³ | 14 |
| 7 through 8 | 21 | Φ1³ Φ9³ | 18 |
| ≥9 | 23 | Φ1³ Φ3 Φ9³ | none |

Only the zero-collision condition is asserted in this table. A distance
fourteen collision in the unique degree-eighteen quotient rules out
correcting seven errors with eighteen bits, regardless of basis.
Conversely even an injective quotient alone is not a metric certificate.

## Proof and finite replay

In R=F₂[X]/(X³⁶−1), a shift-invariant kernel is an ideal corresponding
to a divisor f of (Φ1 Φ3 Φ9)^4. Requiring dimension b counts deg f.
A raw difference collides exactly when it is divisible by f. This turns
the zero-collision question into a finite 5×5×5 divisor order test.
A check with f=Φ9³ still needs a basis with adequate Hamming distance.
The following 18 independent rows provide that basis. Numbers encode
polynomials as binary coefficient vectors. No search is required to
verify either the frontier or the certificate.

```js
const M=[2,4,3,12,18,36,9],F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{
 let p=0n;for(let i=r;i<36;i+=m)p|=1n<<BigInt(i);return p;
}));
const W=[];
function visit(i,un,x){
 if(i===R.length){if(un===F)W.push(x);return;}
 for(const a of R[i])visit(i+1,un|a,x^a);
}
visit(0,0n,0n);
const pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
const rem=(a,b)=>{
 const n=b.toString(2).length;
 while(a&&a.toString(2).length>=n)a^=b<<BigInt(a.toString(2).length-n);
 return a;
};
const mul=(a,b)=>{
 let c=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)c^=a;return c;
};
if(W.length!==144||new Set(W).size!==144)throw Error('words');
const D=[...new Set(W.flatMap((x,i)=>W.slice(0,i).map(y=>x^y)))].map(x=>[pc(x),x]);
D.sort((a,b)=>a[0]-b[0]);
const all=[];
for(let i=0,a=1n;i<=4;i++,a=mul(a,3n))
 for(let j=0,b=1n;j<=4;j++,b=mul(b,7n))
  for(let k=0,c=1n;k<=4;k++,c=mul(c,73n)){
   const f=mul(a,mul(b,c));
   all.push([i+2*j+6*k,i,j,k,D.find(([,x])=>rem(x,f)===0n)?.[0]??99]);
  }
for(const [t,b,i,j,k,d] of [[1,6,0,0,1,4],[2,18,0,0,3,14],
 [6,18,0,0,3,14],[7,21,3,0,3,18],[8,21,3,0,3,18],[9,23,3,1,3,99]]){
 const ok=all.filter(x=>x[4]>2*t&&x[0]<=b);
 if(JSON.stringify(ok)!==JSON.stringify([[b,i,j,k,d]]))throw Error('frontier');
}
const masks=[83103,222490,35261,97064,56021,81151,189367,224064,55231,190695,229506,209987,171759,221054,227042,170351,11155,50291].map(BigInt);
const piv=[];
for(let x of masks){
 for(const p of piv)if((x^p)<x)x^=p;
 if(x){piv.push(x);piv.sort((u,v)=>u>v?-1:u<v?1:0);}
}
if(piv.length!==18)throw Error('basis');
let min=Infinity;
for(const [d,x] of D){
 const z=rem(x,295433n);
 const h=masks.reduce((s,a)=>s+(pc(a&z)%2),0);
 min=Math.min(min,d+h);
}
if(min!==11)throw Error('Hamming distance');
```

The two layers here are exactly separated. The divisor controls the
information that survives equivariance; the marked basis controls the
number of bit flips that can be corrected. A shortest clock carrier
for an autonomous cellular automaton is a different problem.
