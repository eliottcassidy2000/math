# Which fixed shifts make the expanding adjacent Collatz arms hit squares?

This answers the shifted-square question for the [expanding adjacent reversal](https://github.com/eliottcassidy2000/math/blob/e66656ee02d4c73865227aa789bd0a3a41f9bb2a/research/littlewood-collatz-growing-adjacent-first-merge-before-descent.md), not for the fixed Pell pair nor for arbitrary square seeds. Use m≥8, u>0 with 3^(m+1)u≡449 mod 2048. The odd seed is x=2^m u−1. It becomes the lower rail at the reversal,
```
L = (3^(m+1)u−1)/32,          L≡14 mod 64.
M = (3^(m+5)u+4591)/2048     (common height at time m+11).
```
The larger seed has no earlier strict drop by the source's expanding block argument. The statement below concerns one square mark at a time; it does not assert simultaneous squares at different locations on the same arm.

## Exact classification of shifts for all sufficiently large m

| Marked height | Fixed integer shift c admitting infinitely many u for every sufficiently large m | Least nonnegative c |
|---|---|---:|
| Odd seed x | c−1 is a **nonzero** square in Z₂ | 2 |
| Reversal height L of that same arm | 14+c is a square modulo 64 and 64c−2 is a square in Z₃ | 3 |
| Final meeting height M | 9182+4096c is a square in Z₃ | 2 |

If the stated test fails, no u works for all sufficiently large m; in fact once m exceeds the fixed valuation relevant to a failed p-adic condition, every u fails. For each admissible shift and sufficiently large m, CRT gives infinite families in the **square root** variable. Independently removing the finitely many u with an earlier common vertex at unequal times preserves infinitude, as in the source proof. In particular there are adjacent pre-drop joins with arbitrarily late first meeting and a shifted-square mark; an unshifted square at any of the three marked sites is impossible.

**Seed.** Write x+c=t². This is t²≡(c−1)+2^m u₀ modulo 2^(m+11), with u₀=449·3^(−m−1) modulo 2048. If c−1≠0, for large m the right-hand side has the same valuation and low odd unit as c−1; it is a square precisely when the valuation is even and the unit is 1 mod 8. Every root class gives t varying unboundedly and u=(t²−(c−1))/2^m in the required class. If c=1, t²=2^m u with u odd needs even m and u a square. For even m the address forces u≡3 mod 8, a contradiction. For c=2 the right-hand side is a square for **every** m≥8; this also provides an example with an odd square two above the original odd seed, without ever asserting the seed itself is square.

**Reversal.** A prospective L is realized exactly when L≡14 mod 64 and 3^(m+1) divides 32L+1: the reconstructed u=(32L+1)/3^(m+1) has the original marked address. Set L=t²−c. The first condition is t²≡14+c mod 64, the second is (8t)²≡64c−2 mod 3^(m+1). The mod-64 and mod-3 powers combine independently by CRT. Shifts 0 and 1 fail at 64. For shift 2, 64c−2=126=9·14 fails already modulo 27; shift 3 gives 17 modulo 64 and 190≡1 mod 3 and works for every m≥8.

**Meeting.** A prospective M is realized exactly when 3^(m+5) divides 2048M−4591; reconstruction gives the original u address because 81·449≡−4591 mod 2048. Set M=t²−c. Multiplying the congruence by 2 gives (64t)²≡9182+4096c mod 3^(m+5), with no dyadic restriction left. For c=0 the right-hand side is 2 mod 3, for c=1 it has valuation exactly one, and for c=2 it is 1 mod 3, giving the least shift for every m≥8.

Finally a **raw square-sum at the common landing for both adjacent starts** cannot happen: x+M and x−1+M are consecutive positive integers above 1 and cannot both be squares. This separates the shifted one-site question from the raw two-arm square condition in the Pell join search.

## Constructive replay

The following checks prescribed reversal and terminal shifts on the same rising block at lengths m=8,…,50. These are separate constructive families; the terminal replay does not choose a new u halfway through a trajectory.

```js
const mod=(x,m)=>(x%m+m)%m;
function roots(A,d){let M=1n,R=[0n];for(let j=0;j<d;j++){const Q=2n*M;R=R.flatMap(x=>[x,x+M]).filter(x=>mod(x*x-A,Q)===0n);M=Q;}return [M,R];}
function u(m){let a=1n;for(let i=0;i<m+1;i++)a=a*3n%2048n;return mod(449n*rootsInv(a),2048n);}
function rootsInv(a){for(let b=1n;b<2048n;b+=2n)if(a*b%2048n===1n)return b;throw Error(); }
const T=x=>x&1n?(3n*x+1n)/2n:x/2n;
function mate(m,c){const M=2n**BigInt(m),r=u(m),[Q,R]=roots(BigInt(c-1)+M*r,m+11);
 for(let k=0;k<25;k++)for(const a of R){const t=a+Q*BigInt(k),x=t*t-BigInt(c);if(x<3n||mod((x+1n)/M,2048n)!==r||mod(x+1n,M)!==0n)continue;
  const x0=x;let p=x-1n,b=x, seenA=new Set([p]),seenB=new Set([b]),good=true;for(let i=1;i<=m+11;i++){
    p=T(p);b=T(b);if(b<=x0||i<m+11&&(p===b||seenA.has(b)||seenB.has(p))||i===m+11&&(p!==b||seenA.has(b)||seenB.has(p))){good=false;break;}seenA.add(p);seenB.add(b);
  }
  if(good)return [String(t),String(x),String(b),R.length];
 }return null;
}

function pRoot(A,p,d){
 const P=BigInt(p);let z=0n,M=1n;
 for(let k=0;k<d;k++){let v=null;for(let j=0;j<p;j++){const x=z+M*BigInt(j);if(mod(x*x-A,P*M)===0n){v=x;break;}}
  if(v===null)throw Error("no root");z=v;M*=P;}
 return [M,z];
}
const inv=(a,m)=>{let b=m,x=1n,y=0n;for(a=mod(a,m);b;){let q=a/b;[a,b,x,y]=[b,a%b,y,x-q*y];}if(a!==1n)throw Error("inverse");return mod(x,m);};
function prove(m,at){
 const d=m+(at==="reversal"?1:5), C=at==="reversal"?3n:2n, mul=at==="reversal"?32n:2048n, add=at==="reversal"?-1n:4591n;
 const Q=3n**BigInt(d),A=mod((add+mul*C)*inv(mul,Q),Q);
 const [V,r]=pRoot(A,3,d);
 const B=at==="reversal"?64n:1n;
 const root=at==="reversal"?[...Array(64).keys()].map(BigInt).find(x=>x*x%64n===17n):0n;
 let t=r+V*mod((root-r)*inv(V,B),B);t+=2n*V*B;
 const a=t*t-C, U=(mul*a-add)/Q;
 if((mul*a-add)%Q||U%2048n!==u(m))throw Error("address");
 let x=(2n**BigInt(m))*U-1n;
 const y=x;for(let j=0;j<m+(at==="reversal"?5:11);j++)x=T(x);
 if(x!==a)throw Error("landing");
 return [String(y),String(t),String(a)];
}
for(let m=8;m<=50;m++){const r=prove(m,"reversal"),s=prove(m,"terminal");if(m===8)console.log([r,s]);}

```
