# Rule 30: reversible off-center transfer at the first right-wing period break

The [first right-wing break](https://github.com/eliottcassidy2000/math/blob/8a0ac48730173d9fa33264bf5dbc091cc9f62b6f/research/weil-rule30-first-right-wing-period-break-center-visibility.md) and [moving-wing flux](https://github.com/eliottcassidy2000/math/blob/e938a378702dd2dd7b3d307be7fbb705df8344d5/research/rule30-moving-wing-boundary-exact-corner-flux.md) suggest keeping the whole short off-center profile, not just its central read. In the public singleton orbit this profile recovers an exact diagonal on the opposite wing, without any interior-source data.

## Transfer

Take N=2^k, and let d≤N be the first inward right-ray index whose joint period exceeds N. For 0≤q≤N−d, let F_q be the XOR difference of the right-wing contribution through depth d at site q, in the two dyadic halves starting at N and 2N (ending at 2N and 4N). Shallower rays cancel. Put π=(d−1) mod 2, r_0=ceil((d−1)/2), and a_j=u_(r_0+j)(d−1−(r_0+j)). Thus a_j is the opposite-wing bit at inward index π+2j of that row.

Write the finite profile as F(z), with coefficients interpreted only through the permitted degree. For Q(z)=1+z+z² the transfer is

    F(z) = z^π Q(z)^(−1−r_0) A(z²/Q(z)),   A(y)=Σ a_j y^j.

Indeed at the first breaking ray the source difference at time offset r is r_(d−1)(r) in right-ray notation. By the cone it vanishes for r<r_0. For r=r_0+j it equals a_j, and its kernel coefficient at site q is [z^(q−π−2j)] Q^(−1−r_0−j). Here q≤N−d ensures the original coefficient index is <N and the source remains to the right of the read. Frobenius then gives the displayed kernel for both halves. Summing those coefficients gives the transfer.

## Exact redundancy

Each term multiplying a_j starts with z^(π+2j), coefficient 1. Therefore readings at q=π,π+2,… recover the diagonal successively; the opposite parity provides no extra independent bits. A window through degree D≥π has exactly 1+floor((D−π)/2) coordinates when the marked diagonal bits are treated as inputs.

One can also test all redundant coefficients by a single formal involution. Let ι(z)=z/(1+z). Then Q(ι(z))=Q(z)/(1+z)², and z²/Q(z) is invariant under ι. Hence

    F(ι(z)) = (1+z)^(d+1) F(z).

Conversely for formal profiles with order at least π this equation characterizes the transfer image: after dividing by z^π and multiplying by Q^(1+r_0), the series is invariant under ι. Every such invariant is a series in y=z²/Q(z). To prove this, a nonzero invariant cannot have odd leading order j, since substitution by ι changes the coefficient at j+1 by one for odd j. Subtract the matching power of y to remove its even leading term, and iterate in the formal topology. For data through a finite cut, the unit diagonal of the transfer itself is the direct reconstruction rule.

## Replay

The code constructs the actual right-wing clock and verifies the off-center transfer and involution at all 434 sampled positions.

```js
let older=new Uint8Array(1), last=Uint8Array.of(1), p=1, exponents=[0],bits=[last];
for(let j=1;j<=40;j++){
 const inc=t=>last[t%last.length]|older[t%older.length];
 let parity=0;for(let t=0;t<p;t++)parity^=inc(t);
 const q=parity?2*p:p, now=new Uint8Array(q);
 for(let t=0;t<q-1;t++)now[t+1]=now[t]^inc(t);
 if((now[q-1]^inc(q-1))!==0)throw Error("period");
 older=last;last=now;p=q;bits.push(now);exponents.push(Math.log2(p));
}
const mask=(1n<<41n)-1n;
const div=v=>{let q=0n;for(let j=0;j<=40;j++){const a=(v>>BigInt(j))&1n;q^=a<<BigInt(j);v^=a<<BigInt(j+1);v^=a<<BigInt(j+2);}return q;};
const mul=(v,w)=>{let q=0n;for(let j=0;j<=40;j++)if((w>>BigInt(j))&1n)q^=v<<BigInt(j);return q&mask;};
const power=(z,n)=>{let t=1n;for(let i=0;i<n;i++)t=mul(t,z);return t;};
const coef=(x,j)=>j<0?0:Number((x>>BigInt(j))&1n);
const Qneg=[1n];for(let t=1;t<=50;t++)Qneg.push(div(Qneg.at(-1)));
const zeta=mask^1n;
let checks=0;
for(let k=5;k<=15;k++){
 const N=2**k,d=exponents.findIndex(e=>e>k),D=Math.min(40,N-d);
 if(d<0||D<0)continue;
 let F=0n, T=0n;
 const pi=(d-1)&1,r0=Math.ceil((d-1)/2);
 for(let q=0;q<=D;q++){let a=0;
  for(let t=0;2*t<=d+q-1;t++){
   const get=(j,x)=>bits[j][x%bits[j].length];
   const g=x=>get(d,x)&get(d-1,x);
   a^=(g(N+t)^g(2*N+t))*coef(Qneg[t+1],d+q-1-2*t);
  }
  F|=BigInt(a)<<BigInt(q);checks++;
 }
 for(let j=0;pi+2*j<=D;j++){const a=bits[d-1][(r0+j)%bits[d-1].length];if(a)T^=Qneg[r0+j+1]<<BigInt(pi+2*j);}
 const low=(1n<<BigInt(D+1))-1n;
 if(((F^T)&low)!==0n)throw Error("transfer "+k);
 let sub=0n,p=1n;for(let j=0;j<=D;j++){if(coef(F,j))sub^=p;p=mul(p,zeta);}
 if(((sub^mul(power(3n,d+1),F))&low)!==0n)throw Error("involution "+k);
}

console.log(checks);
```

This is an isolated right-wing calculation, not a test of the full center word or a determination of its interior-source parity.
