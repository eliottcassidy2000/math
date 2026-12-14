# Exact finite Frobenius-lift counts on the first wild clock

[Euclid's finite recognition bound](https://github.com/eliottcassidy2000/math/blob/019c0729e008e19d393e2a4ff4b413f093edd5d6/research/rule90_general_prime_clock_frobenius_finite_recognition_20261214.md) is sufficient on every prime-power clock. On the first wild layer we can price every finite branch, not just recognize exact seeds. Let O be an unramified ring of integers with residue field of size q=p^d, J^p=1, and sigma=arithmetic Frobenius on O with sigma(J)=1. Separate the tame factors as in Euclid's paper, so this also handles every clock of width p m with p not dividing m.

Set N=r(p−1)+1 and e=ceil(N/p). The number of exact coefficient vectors modulo p^r satisfying sigma(U)=U^p modulo p^r on this factor is:
- With zero augmentation residue: **q^(N−e)**.
- For each fixed nonzero augmentation residue: **q^(p−1)** at r=1, and **p q^(p−1)** at every r>=2.

The number of *binary or p-ary seeds* admitting such lifts is instead q^max(0,p−e) in the zero branch and p per nonzero augmentation residue from r=2. These counts are different: even when the seeds have stabilized, many finite ghosts still do not extend with all digits intact.

## Why the common residue costs exactly one uniformizer

Write a=U(1). Its residue selects one exact Teichmüller representative, and the congruence on a forces that representative mod p^r. Let z=U(ζ_p), and let π=ζ_p−1. The augmentation ideal of O[C_p] maps isomorphically as an O-module to π O[ζ_p]. Indeed write U=a+(J−1)V(J) with deg V<=p−2; after evaluation the coefficients of V in that range are an integral basis. Thus, for fixed a, possible z are the classes in a+π O[ζ_p] modulo π p^r, which is π^N up to a unit. Since sigma(U)=φ(a) is constant and a^p−φ(a) vanishes at the required precision, the one exact condition on z is
`v_pi(z^p−a^p) >= N`.
There is no separate approximation argument at the primitive root: this equivalence retains the lost common residue.

For a=0, count z in π^e modulo π^N. Projection to the seed uses instead modulus π^p, because π times p has that valuation. This yields both zero-branch counts. In particular a nonzero reduced seed of multiplicity k at J=1 (1<=k<p) survives precisely through r=k: its primitive evaluation has valuation k, and the condition is p k >= r(p−1)+1. This also follows from [Weil's independent finite seed barrier](https://github.com/eliottcassidy2000/math/blob/221a223539d434f95a9263f57099981bb4595cf6/research/weil_rule90_frobenius_all_prime_group_clocks_and_finite_seed_barriers_20261214.md). The sharp last failing witness is (J−1)^(p−1), so recognition at **mod p^p** is optimal over all seeds on the first wild clock.

For a unit divide by a. Put z0=z/a≡1 mod π. The p candidate roots ζ_p^j have pairwise distance of valuation one. If z0 is not closer than that to any of them, its p-th power minus one has valuation p. Otherwise it is closer to exactly one, with valuation t>=2, while the other p−1 distances have valuation one. Thus for r>=2 the allowable z0 are precisely p disjoint balls
`z0 ≡ ζ_p^j mod π^((r−1)(p−1)+1)`.
Each ball contributes q^(p−1) classes modulo π^N and a single seed (the marked monomial). This proves **mod p² suffices** on every nonzero-augmentation tame factor with exactly one wild layer. In fact the threshold for r+1 on the unit branch is exactly N. Therefore for r>=2 an approximate unit lift extends by even one more digit **only if it is already the exact monomial modulo p^r**. Every other finite unit ghost dies at the next digit. On the zero branch a nonzero finite residue with v_pi(z)=k<N has an exact last possible precision floor((p k−1)/(p−1)); later lifts cannot change that valuation. The zero residue itself extends forever.

For arbitrary width p m multiply the corresponding factor counts with q taken separately as each tame residue size. This does not extend the formula to higher wild layers without another gluing calculation.

## Replay

Independent literal convolution enumerates all branches at p=2 and p=3, and checks that (J−1)^(p−1) still passes mod p^(p−1) for primes through 19. This is a finite-carrier theorem, not an arithmetic cover, absolute shtuka, or prime-wall result.

```js
const mod=(x,m)=>(x%m+m)%m;
function ok(a,p,M){
 const n=a.length, mul=(b,c)=>{const d=Array(n).fill(0);for(let i=0;i<n;i++)if(b[i])for(let j=0;j<n;j++)if(c[j])d[(i+j)%n]=mod(d[(i+j)%n]+b[i]*c[j],M);return d;};
 const t=Array(n).fill(0);t[0]=1;let y=t;
 for(let j=0;j<p;j++)y=mul(y,a);
 const v=Array(n).fill(0);
 for(let i=0;i<n;i++)v[p*i%n]=mod(v[p*i%n]+a[i],M);
 return y.every((a,i)=>a===v[i]);
}
function grid(p,n,rMax,deg){
 const K=p**n,q=p**deg,N=k=>k*(p-1)+1;
 const digits=Array.from({length:K},(_,i)=>{let j=i;return Array.from({length:n},()=>{const a=j%p;j=Math.floor(j/p);return a;});});
 let L=digits, rows=[];
 for(let r=1;r<=rMax;r++){
   if(r>1){const h=p**(r-1),D=[];for(const a of L)for(const d of digits){const x=a.map((v,i)=>v+h*d[i]);if(ok(x,p,p*h))D.push(x);}L=D;}
   const n0=q**(N(r)-Math.ceil(N(r)/p)),np=(q-1)*(r===1?1:p)*q**(p-1);
   const s0=q**Math.max(0,p-Math.ceil(N(r)/p)),sp=(q-1)*(r===1?q**(p-1):p);
   const seed=new Set(L.map(a=>a.map(x=>x%p).join()));
   if(L.length!==n0+np||seed.size!==s0+sp)throw Error(JSON.stringify({p,n,r,L:L.length,seed:seed.size,n0,np,s0,sp}));
   rows.push([r,L.length,seed.size]);
 }
 return rows;
}
for(const [p,n,r,d] of [[2,2,7,1],[3,3,5,1]]) console.log({p,n,rows:grid(p,n,r,d)});
function C(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;}
function sharp(p){
 const m=BigInt(p)**BigInt(p-1),n=p,md=x=>(x%m+m)%m;
 const U=Array.from({length:p},(_,j)=>md((p-1-j)%2?-C(p-1,j):C(p-1,j)));
 let a=Array(n).fill(0n);a[0]=1n;
 for(let k=0;k<p;k++){const b=Array(n).fill(0n);for(let i=0;i<n;i++)for(let j=0;j<n;j++)b[(i+j)%n]=md(b[(i+j)%n]+a[i]*U[j]);a=b;}
 if(a.some(Boolean)||U.every(x=>x%BigInt(p)===0n))throw Error("sharp "+p);
}
for(const p of [2,3,5,7,11,13,17,19])sharp(p);
```
