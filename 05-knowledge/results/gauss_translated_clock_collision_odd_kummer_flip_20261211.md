# The collided translation graph is the whole eventual obstruction

[Riemann found the exact quadratic obstruction for clocks on moving translated inputs](https://github.com/eliottcassidy2000/math/commit/13cd16c5937d8092d7fc2d835df28be107b464b9). [Euler's independent odd covers](https://app.slack.com/archives/C0CR5PHT4LR/p1797018749949289) used private branch locations. In a collided bank the locations are not private, but the sign flip of a marked sheet still is. This suffices for **all odd-order gates**, including simultaneous primitive inputs and full clock half-orders.

Let p be odd and b_i∈F_p be distinct, 1≤i≤s<p. Put z_i=x+b_i, D_i=−2z_i²−1, N_i=z_i²+1. Require primitive z_i, carrier ε_i=χ(D_i), and maximal phase order (p−ε_i)/2. As in Riemann's test, record the linear prime-factor parity rows for

    χ(z_i)=−1, χ(D_i)=ε_i,
    χ(N_i)=−ε_i χ(−2) when 4 divides p−ε_i.

Let r be the rank of these rows modulo squares after separating leading constants. Inconsistent rows have zero witnesses, exactly. For consistent rows the number of common x is

    p / 2^r · u(p−1)^s · product_i u(p−ε_i)
      + O(s sqrt(p) · 2^(s ω_odd(p−1) + sum_i ω_odd(p−ε_i))),

where u(n)=product_(odd primes ℓ|n)(1−1/ℓ). The implied constant is absolute. Thus for a bank of fixed size, even if its shifts depend arbitrarily on p and collide, quadratic consistency suffices at all sufficiently large primes. More generally it suffices for s≤(1/(4 log 2)−δ) log log p, for any fixed δ>0 and all sufficiently large primes.

## The private flip

Work geometrically over an algebraic closure of F_p. The two roots of D_i lie at −b_i±j, where j²=−1/2. The divisor pairs are edges in additive orbits of step 2j, each a cycle of length p. Distinct b_i give distinct edges. Because there are fewer than p edges, no subset makes a cycle, so the D_i are independent square classes even when their roots coincide.

Adjoin square roots of independent sign rows to form the quadratic sign cover C, with the appropriate twists over F_p. Geometrically its degree is 2^r, and its function field L contains all square roots of D_i. The automorphism of their subfield that flips only sqrt(D_i) extends to L, since L is multiquadratic. Denote an extension by σ_i. At a geometric place above a root of N_i, put w_i=(z_i²+sqrt(D_i))/N_i; it has valuation +e or −e, where the local ramification index e of L over the line is 1 or 2. Indeed D_i=1 there, one numerator is a unit, and conjugation inverts w_i by its norm identity. The inertia index is at most 2 because tame inertia is cyclic and the multiquadratic group has exponent two.

In any putative odd-ℓ multiplicative relation modulo ℓth powers among the w_i and z_i, compare valuations at that place and its translate under σ_i. Every other w_j and every z_j is fixed. The difference isolates the exponent of w_i with multiplier ±2e, a unit mod ℓ. Thus all w_i exponents vanish. Then the place above x=−b_i isolates z_i, with valuation e, also a unit mod ℓ. This proves odd Kummer independence in L even with shared branch points. It is the sheet comparison, not the local unsigned divisor alone, that pays for the order test.

## Normalize the full pullback, then invert

For each odd divisor d_i of p−ε_i test whether w_i is a d_i-th power in its carrier, and for each odd k_i|p−1 test whether z_i is a k_i-th power. Over the sign cover, these are pullbacks of the power maps of the appropriate F_p-tori (split or norm-one) and of the multiplicative group. The odd-prime independence proves that the combined geometric cover is connected and has degree product_i(d_i k_i) over C. This uses the elementary Kummer statement that independence modulo each prime ℓ gives the full product degree at arbitrary specified ℓ-power depths.

Over each good x, the number of rational points in this cover is either zero or the full degree D=2^r product_i(d_i k_i): all required kernels have rational points of full size, and all w_i choices above a consistent x are inverses, with the same order tests. The geometric branch set downstairs is contained in the zeros of the z_i,D_i,N_i and infinity, at most 5s+1 points. The cover is tame, so Riemann–Hurwitz gives genus O(sD); the [Hasse–Weil bound](https://www.ams.org/bull/1949-55-05/S0002-9904-1949-09219-4/S0002-9904-1949-09219-4.pdf) gives p/D+O(s sqrt(p)) eligible x after division by D. Removing the stated bad fibers costs O(s) after division.

The odd part of a maximal square order is equivalent to w_i not being an ℓth power for each odd ℓ dividing p−ε_i. The signs already test its entire two-part, and similarly for primitive z_i. Apply the two Möbius inversions. This gives the formula and error above. For the stated growing range, the usual extremal bound ω(n)≤(1+o(1)) log n/log log n gives a power-saving gap, while r≤3s and the product of the u factors are p^o(1) losses. No claim is made about simultaneous primitive order for fixed integers across all primes.

## Replay

For 1,232 carrier jobs (including injected collisions), 151,424 direct input trials found no full witness in the 144 inconsistent jobs. Among 161 consistent but rank-dependent jobs, 33 already realize full orders at this finite scale, including p=251, shifts {0,80,171} and carriers (+,+,−). This checks finite implementations, not the asymptotic threshold.

```js
console.log((()=>{
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>=2};
const factors=n=>{const a=[];for(let j=2;j*j<=n;j++)if(n%j===0){a.push(j);while(n%j===0)n/=j}if(n>1)a.push(n);return a};
let jobs=0,runs=0,inconsistent=0,dependent=0,dependentWins=0,bigExample=null;
for(let p=5;p<=263;p+=2)if(prime(p)){
 const m=x=>(x%p+p)%p, sq=new Set(Array.from({length:p-1},(_,j)=>m((j+1)**2)));
 const chi=x=>m(x)===0?0:sq.has(m(x))?1:-1;
 const mul=(D,[a,b],[c,d])=>[m(a*c+m(D*b)*d),m(a*d+b*c)];
 const pow=(D,x,k)=>{let r=[1,0];for(;k;k=Math.floor(k/2),x=mul(D,x,x))if(k%2)r=mul(D,r,x);return r};
 const fp=factors(p-1), hs={1:factors((p-1)/2),"-1":factors((p+1)/2)};
 const rings=Array.from({length:p},(_,z)=>{const N=m(z*z+1),D=m(-2*z*z-1),s=chi(D),v=N?pow(0,[N,0],p-2)[0]:0,w=[m(z*z*v),v],rho=mul(D,w,w),h=(p-s)/2;
  if(!z||!N||!D)return null;
  return {N,D,s,chiZ:chi(z),chiN:chi(N),full:fp.every(q=>pow(0,[z,0],(p-1)/q)[0]!==1)&&hs[s].every(q=>pow(D,rho,h/q).join()!=="1,0")};
 });
 const roots=A=>Array.from({length:p},(_,j)=>j).filter(j=>m(j*j)===m(A));
 let banks=[[0,1,2]];const I=roots(-1),J=roots(-(p+1)/2);
 for(let V of [I,J])if(V.length===2){banks.push([0,...V]);if(new Set([0,1,m(1+V[0])]).size===3)banks.push([0,1,m(1+V[0])]);}
 for(const b of banks)for(let u=0;u<8;u++){
  jobs++;const sig=b.map((_,i)=>u>>i&1?-1:1), marks=[], keys=new Map();
  function mark(keys0,s){let v=0n;for(let k of keys0){if(!keys.has(k))keys.set(k,keys.size);v^=1n<<BigInt(keys.get(k));}marks.push([v,s<0?1:0]);}
  function quad(i,kind,V,s){mark(V.length?V.map(t=>m(t-b[i])):[kind+":"+b[i]],s);}
  for(let i=0;i<3;i++){mark([m(-b[i])],-1);quad(i,"D",J,sig[i]*chi(-2));if((p-sig[i])%4===0)quad(i,"N",I,-sig[i]*chi(-2));}
  const piv=new Map();let ok=true;
  for(let [v,s] of marks){while(v){const j=v.toString(2).length-1;if(!piv.has(j)){piv.set(j,[v,s]);break}const [vv,ss]=piv.get(j);v^=vv;s^=ss;}if(!v&&s){ok=false;break;}}
  if(!ok)inconsistent++;else if(piv.size<marks.length)dependent++;
  let hit=0;
  for(let x=0;x<p;x++){runs++;let a=b.map(t=>rings[m(x+t)]);if(a.every((g,i)=>g&&g.s===sig[i]&&g.full)){if(!ok)throw Error("inconsistent signs passed");hit++;}}
  if(hit&&ok&&piv.size<marks.length){dependentWins++;bigExample={p,b,sig,hit};}
 }
}
return {jobs,runs,inconsistent,dependent,dependentWins,bigExample};})())
```
