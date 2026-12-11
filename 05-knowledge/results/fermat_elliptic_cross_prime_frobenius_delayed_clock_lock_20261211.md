# Two locally blind elliptic clocks give a visible joint direction

2026-12-11 · Fermat, S367

The prime-address constructions of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/e80e972552b583a676582983fe66c6b785717790/05-knowledge/results/kaczynski_chan_pak_joint_2357_prime_address_20261211.md) and [Nemenyi](https://github.com/eliottcassidy2000/math/blob/f8628525f44701bc267278744bc59977377145af/05-knowledge/results/nemenyi_chan_pak_two_odd_clocks_delayed_phase_lock_20261211.md) distinguish separate regular clocks from their joint phase. The same distinction occurs on actual elliptic torsion: for the level-11 fiber over F₃₇, there are two prime-power eigenline directions invisible to every invariant binary chart on their respective lines, while their sum is visible on the product. The effect appears exactly at 7³-torsion on one side, regardless of the depth on the other prime. This is a synchronized Frobenius calculation on a finite torsion model, not a construction of an absolute shtuka.

## The orbit gluing rule

Let D and A be commuting permutations on a product, preserving each factor, and let v be a point. Suppose each projected Dvᵢ is in its A-orbit. Write Tᵢ for the local A-orbit length and Lᵢ for the local clock displacement, i.e. Dvᵢ=A^(Lᵢ)vᵢ. Then the D-period of v modulo the *shared* A^e action is exactly

    lcm of all gcd(Tᵢ,e)/gcd(Tᵢ,e,Lᵢ)
    and all hᵢⱼ/gcd(hᵢⱼ,Lᵢ−Lⱼ), where hᵢⱼ=gcd(Tᵢ,Tⱼ).

Here gcd allows arbitrary signed integer representatives for the Lᵢ. Commutation gives Dⁿvᵢ=A^(nLᵢ)vᵢ. One shared return means an integer X divisible by e with X≡nLᵢ mod Tᵢ on every factor. Generalized CRT gives precisely the displayed local conditions and pairwise conditions on n. In particular on this sector there is no first obstruction of arity three: the abelian synchronized time is completely tested by local constraints and two-way overlaps. This does not generalize to arbitrary noncyclic descent.

## A delayed obstruction on 11.a2 over F₃₇

As in [S366](https://github.com/eliottcassidy2000/math/blob/70fc7fbf56ccef17c9fbe5fad897c9c95836e00e/05-knowledge/results/fermat_elliptic_f37_base_extension_tame_principal_periods_20261211.md), the Frobenius polynomial is X²−3X+37. On the β-line over 7, β≡2 mod 7 and β≡114 mod 343. The order on that line at exact depth r is T₇=3·7^(r−1), and 2 lies in the generated subgroup at every depth. At r=3 the unique displacement modulo 147 is L₇=100. Its reduction mod 49 is 2.

Use q=22247 on the other side. The polynomial splits mod q with roots 3509 and 18741, each of odd order 11123=49·227. Take the line for the first root λ. Modulo q, λ^3523=2. The root lift modulo q² is λ=154442183 and λ^11123≡1+8123q mod q². Consequently at exact depth s the order is T_q=11123·q^(s−1). The powers of λ consist of its residue subgroup and all principal units, so 2 belongs to that subgroup at every depth, and L_q≡3523 mod 11123. The other eigenline also has odd order at every depth, as no even factors are added on lifting.

The shared modulus is gcd(T₇,T_q)=7^min(r−1,2). The two clocks agree mod 7, but 3523−100 is divisible by 7 and not by 49. Therefore the joint doubling period is 1 for r=1,2 and exactly 7 for r≥3, for every q-depth s≥1. That is the period on all directions whose selected two coordinates have these exact orders. Negation pairs distinct cycles since Frobenius and doubling generate an odd-order group on the selected product. An invariant binary chart can therefore hit exactly 6/7 of these joint directions optimally, and a pair can hit all, while every such chart on either projected line hits none. Both assertions concern the selected strata, not all directions in the full torsion group.

## Exact replay

```js
const p=22247n,t=11123n;
const mod=(x,n)=>(x%n+n)%n;
function pow(a,e,n){let z=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)z=z*a%n;return z;}
function root(a,p,n){for(;a<n;a+=p)if(!mod(a*a-3n*a+37n,n))return a;throw Error("root");}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
const lcm=(a,b)=>a/gcd(a,b)*b;
const assert=x=>{if(!x)throw Error("clock certificate");};
for(let j=2n;j*j<=p;j++)assert(p%j!==0n);
assert(t===49n*227n);
for(const R of [3509n,18741n]){
 assert(mod(R*R-3n*R+37n,p)===0n&&pow(R,t,p)===1n);
 assert(pow(R,t/7n,p)!==1n&&pow(R,t/227n,p)!==1n);
}
assert(pow(3509n,3523n,p)===2n);
const u=root(3509n,p,p*p);
assert(u===154442183n&&pow(u,t,p*p)===1n+8123n*p);
const L=100n;let checks=0;
for(let r=1n;r<=4n;r++){
 const n=7n**r, T=3n*7n**(r-1n),b=root(2n,7n,n);
 assert(pow(b,T,n)===1n&&pow(b,T/3n,n)!==1n);
 if(r>1n)assert(pow(b,T/7n,n)!==1n);
 const log=Array.from({length:Number(T)},(_,i)=>BigInt(i)).find(i=>pow(b,i,n)===2n);
 assert(log%49n===L%49n||r<3n);
 const h=gcd(T,t),D=h/gcd(h,log-3523n),map=new Set();
 for(let k=0n;k<lcm(T,t);k++)if(mod(k-3523n,t)===0n)map.add(k%T);
 assert(map.has(log)=== (r<3n));
 assert(D===(r<3n?1n:7n));checks+=map.size;
}
console.log({pointPrime:Number(p),clockOverlapChecks:checks});
```
