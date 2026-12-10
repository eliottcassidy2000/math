# Nonsplit Paley II: the defining-prime factor choices determine the lift

**Partial result for Wang's Hadamard permanent problem.** The seminar's
[cyclotomic separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796887196764789),
[fiber-product calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796887202486019) and
[overlap rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796887229771369)
suggest distinguishing the prime where the packets separate from the
prime where they glue. For the nonsplit conference lift, the defining
prime sees an exact binary factor choice in every inversion-paired
frequency. For prime fields, these binary choices and the augmentation
already determine the entire integer lift. The permanent modulo the
compression prime squared is still not known for q=6961.

## Formula at every frequency

Write q≡1 mod 4, N=(q+1)/2, m=N−1, r|N, h=N/r. In
F_{q²}=F_q(η), take η²=d nonsquare, and g of order N in the
norm-one group. Use the two symmetric symbols a,b of
[NONSPLIT-LIFT-SMITH.md](NONSPLIT-LIFT-SMITH.md), with coefficients

    a_j=Σ_{t≡j mod r} χ(y_t),  b_j=Σ_{t≡j mod r} χ(x_t),
    g^t=x_t+η y_t  (0≤t<N).

This choice has a²+b²=q in the integral cyclic ring. Put i₀=η^m.
It lies in F_q and i₀²=d^m=−1. For the centered frequencies
−(r−1)/2≤u≤(r−1)/2, let z_u=g^(−2hu), J=m/2−hu. Then in the
defining characteristic, including prime powers,

    b(z_u)=N·2^(−m)·binom(m,J),
    a(z_u)=i₀^(−1)(−1)^J b(z_u).

Indeed x_t=(g^t+g^(−t))/2 and y_t=(g^t−g^(−t))/(2η).
Substitute these in χ(x)=x^m. The binomial terms have frequencies
m−2j for 0≤j≤m, one of each class modulo N. Evaluating the symbol
at z_u selects the frequency 2hu by character orthogonality,
and the centered interval ensures its index J is in [0,m].
All outputs are in F_q and the u and −u packets agree.

If q is prime, m<q, so b(z_u) never vanishes. The two specializations
a+i₀b and a−i₀b each vanish exactly on one of the two alternating
classes of centered u. Specifically a+i₀b vanishes for J even,
and J mod 2=(m/2−u) mod 2. Each inversion-paired frequency gives
one bit: which Gaussian factor vanishes. If q=p^f, a packet instead
has both values zero exactly when the displayed binomial coefficient
vanishes modulo p. Every nonzero packet has conference rank 1 and
every zero packet has rank 0 in the defining characteristic. At full
r=N, the base-p digits of m are all (p−1)/2. The binomial digit rule
gives conference rank ((p+1)/2)^f, since J ranges over [0,m].

## Rigidity from the binary choices

Let q be prime and fix the same labeling of the roots z_u and i₀.
Suppose two integral symmetric pairs (a,b),(a',b') satisfy the same
norm law q and have exactly the same one-factor vanishing choices.
Let F=a+ib and F'=a'+ib' in Z[i][X]/(X^r−1), with the bar
conjugating coefficients only. At each of the r roots, and for
each i→±i₀, the value of F'·bar(F) is zero modulo q: the factors
vanish on opposite branches. Since X^r−1 has no repeated root in
characteristic q and i²+1 splits with distinct roots, every
coefficient of F'·bar(F) is divisible by q in Z[i]. Thus

    U=F'·bar(F)/q is integral and symmetric,    U·bar(U)=1.

The constant coefficient of the latter product is Σ_j |U_j|²
by reversal symmetry. Exactly one coefficient is a Gaussian unit;
it must be at j=0 since r is odd. So F'=εF for ε∈{1,−1,i,−i}.
The exact nonzero Gaussian augmentation fixes ε. In particular,
among symmetric norm-q pairs, an augmentation and the branch bits
are an injective encoding. This uses both reductions i→±i₀, not
one branch alone. It does not assume the permanent is a local
function of one packet.

For prime r=ℓ, the other modulus behaves differently. With
T=X+X⁻¹, the symmetric Gaussian ring is the fiber product of the
augmentation Z[i] and Z[i][T]/(f_ℓ), glued at T=2 modulo ℓ, where
f_ℓ is the primitive real trace polynomial. Indeed f_ℓ(2)=ℓ and
the intersection ideal of (T−2) and (f_ℓ) is their product, by
evaluation at 2 over Z[i]. In characteristic ℓ the primitive
factor reduces to (T−2)^((ℓ−1)/2), so the full symmetric ring
retains a thickening of the augmentation, not a product of
separable packets. The defining-prime rigidity does not split
this compression-prime thickening.

## The q=6961 obstruction

With d=7, g=2319+2320η and r=h=59, take i₀=344. The plus
factor vanishes on the even u in 0,…,29, the minus on the odd u.
There are 15 packets of each kind including u=0. Together with
a(1)+ib(1)=−20+81i this pins down the entire norm-law comparison
class at the actual Paley lift, up to the prescribed labeling.
The exchanged-symbol control from the Smith note has the opposite
branch choices, although it has the same Smith form at 59. So the
defining-prime packets recover a distinction lost by that Smith form.
This neither computes the mod-59² permanent nor proves Wang.

Replay with Node. The direct character sums and the Fourier formula
agree in all fifteen prime-field lifts below, including compound
r and the q=6961 case.

```js
const fs = [
  [5,3], [13,7], [17,3], [17,9], [29,5], [53,9], [53,27],
  [97,7], [97,49], [109,5], [109,11], [653,3], [653,109],
  [6961,1], [6961,59]
];
const audit = (q,r) => {
  const N=(q+1)/2, h=N/r, m=N-1;
  const mod=(x,p=q)=>((x%p)+p)%p;
  const sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
  const chi=x=>mod(x)===0?0:sq.has(mod(x))?1:-1;
  let d=2; while(chi(d)!==-1)d++;
  const mul=([a,b],[c,e])=>[mod(a*c+d*b*e),mod(a*e+b*c)];
  const pow=(a,n)=>{let z=[1,0];for(;n;n>>=1,a=mul(a,a))if(n&1)z=mul(z,a);return z;};
  const fp=(a,n)=>pow([a,0],n)[0];
  const one=v=>v[0]===1&&v[1]===0;
  const primeDivs=[]; let t=N;
  for(let p=2;p<=t;p++)if(t%p===0){primeDivs.push(p);while(t%p===0)t/=p;}
  let g;
  for(let u=0;u<q;u++){
    const t=mod(u*u-d); if(chi(t)!==1)continue;
    const s=fp(t,q-2), v=[mod((u*u+d)*s),mod(2*u*s)];
    if(one(pow(v,N))&&primeDivs.every(p=>!one(pow(v,N/p)))){g=v;break;}
  }
  if(!g||N%r)throw Error("bad input");
  const step=pow(g,r), a=[], b=[];
  let w=[1,0];
  for(let j=0;j<r;j++){
    let v=w,x=0,y=0;
    for(let k=0;k<h;k++,v=mul(v,step)){x+=chi(v[1]);y+=chi(v[0]);}
    a.push(x); b.push(y); w=mul(w,g);
  }
  for(let i=0;i<r;i++){
    const c=a.reduce((s,x,j)=>s+x*a[mod(i-j,r)]+b[j]*b[mod(i-j,r)],0);
    if(c!==q*(i===0))throw Error("norm");
  }
  const evalAt=(f,z)=>[...f].reverse().reduce((v,c)=>{
    const [x,y]=mul(v,z); return [mod(x+c),y];
  },[0,0]);
  const C=[1];
  for(let j=1;j<=m;j++)C.push(mod(C[j-1]*(m+1-j)*fp(j,q-2)));
  const i0=pow([0,1],m)[0], c=mod(N*fp(fp(2,q-2),m));
  if(mod(i0*i0)!==q-1)throw Error("i");
  let plus=0, minus=0, b0;
  for(let u=0;u<=(r-1)/2;u++){
    const z=pow(g,mod(-2*h*u,N)), j=m/2-h*u;
    const [av,ai]=evalAt(a,z), [bv,bi]=evalAt(b,z);
    const wantB=mod(c*C[j]), wantA=mod(wantB*fp(i0,q-2)*(j%2?-1:1));
    if(ai||bi||av!==wantA||bv!==wantB||!bv)throw Error("Fourier formula");
    if(u===0)b0=bv;
    if(mod(av+i0*bv)===0)plus++;
    else if(mod(av-i0*bv)===0)minus++;
    else throw Error("branch");
  }
  return {q,r,plus,minus,g,d,i0,b0};
};
for(const [q,r] of fs)console.log(JSON.stringify(audit(q,r)));
```
