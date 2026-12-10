# Exact affine voltage laws on minimum Hamilton domino covers

This complements [Euler's contraction bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796936018876499). In [Gauss's minimum-domino model](https://github.com/eliottcassidy2000/math/commit/572f77c1d54389eb784004e948771c786287a2cf), fixing the omitted residue link leaves a path of L=d−1 links with Q states per site and a forbidden permutation on each adjacency. Recursively relabel so the forbidden successor is the same state. The uniform legal path is the stationary chain with transition T=(J−I)/(Q−1).

Let the state space be a finite abelian group H of size Q≥2. At site i mark state x by a_i+φ_i(x), where φ_i:H→G is a surjective homomorphism to one finite abelian group. Put a=Σa_i and Φ=Σφ_i. For a character χ of G set ψ_j=χ◦(φ_1+⋯+φ_j). The exact Fourier law of the voltage Z is
```
E χ(Z) = 0                           if ψ_L ≠ 1;
E χ(Z) = χ(a)·(−1/(Q−1))^m           if ψ_L = 1,
m = #{1≤j<L: ψ_j ≠ 1}.
```
A fixed winding baseline can be included in a. Proof: multiplication by a mark advances the Fourier character by χ◦φ_i. In between, T multiplies the constant character by 1 and every other character by −1/(Q−1). The final uniform average retains only the trivial character. Symmetry of T supports reading from either end; if total character is trivial, prefixes and suffixes give the same count.

**Uniformity:** the distribution is exactly uniform iff Φ is onto. Every character killing im Φ has a nonzero coefficient. For identical quotient maps this is gcd(L,|G|)=1, with m=L−L/r on a surviving character of order r.

**Support:** for Q≥3 and L≥3, minimum covers with just this one omission realize every voltage. For nontrivial χ with ψ_L=1, the first and last proper prefix are nontrivial and two successive prefixes cannot both be trivial. Thus m≥ceil(L/2); the difference of any residue probability from 1/|G| is at most (|G|−1)/[|G|(Q−1)^ceil(L/2)]<1/|G|. At L=2 all voltages occur except that if Q=|G| and Φ=0, only a is missing: given the first state, there are |ker φ_2| second states solving the required equation, and only equality with the first state is forbidden. L=1 is uniform.

In the abelian physical domino model the marks can be programmed: the upper u+2w arc at the start of a domino belongs to that unique domino choice as its upper arc. Put its incremental voltage on that arc and zero on the other types. Prescribed pure layers may introduce a fixed baseline. This does not assign an affine form to arbitrary existing marks or settle general Lovász.

## Alternating ordered group marks

If the states are a finite possibly nonabelian group G of order Q, read x_1 x_2^−1 x_3 x_4^−1 ⋯ in site order. The differences y_i=x_i x_(i+1)^−1 are independent uniform off the identity and independent of the final state (the change of variables is a bijection). For even L=2k, the voltage is y_1 y_3 ⋯ y_(2k−1), with exact law u+(−1/(Q−1))^k(δ_e−u), where u is Haar. For odd L the final independent x_L makes the voltage exactly Haar. This result is for the ordered marks, not a claim that arbitrary original nonabelian Cayley voltages read in that order.

## Exact replay

The cyclic case is checked on 9,856 residue counts. The sliding dynamic program counts paths directly; the independent formula uses integral Ramanujan sums.
```js
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,m)=>(a%m+m)%m;
const mu=m=>{let e=1;for(let p=2;p<=m;p++)if(m%p===0){m/=p;if(m%p===0)return 0;e=-e}return e};
const ram=(k,z)=>{let r=0;for(let a=1;a<=k;a++)if(k%a===0&&z%a===0)r+=a*mu(k/a);return r};
let seed=9001, checks=0;
const pick=n=>{seed=(1664525*seed+1013904223)>>>0;return seed%n;};
for(let g=2;g<=9;g++)for(let mult=1;mult<=2;mult++)for(let L=1;L<=7;L++)for(let test=0;test<16;test++){
 const Q=g*mult, units=Array.from({length:g-1},(_,i)=>i+1).filter(i=>gcd(i,g)===1);
 const a=Array.from({length:L},(_,i)=>test===0?1:test===1?(i%2?g-1:1):units[pick(units.length)]);
 let D=Array.from({length:Q},(_,x)=>Array.from({length:g},(_,t)=>t===a[0]*x%g?1:0));
 for(let i=1;i<L;i++){const E=Array.from({length:Q},()=>Array(g).fill(0));for(let x=0;x<Q;x++)for(let y=0;y<Q;y++)if(x!==y)for(let z=0;z<g;z++)E[y][(z+a[i]*y)%g]+=D[x][z];D=E}
 const A=D.reduce((s,v)=>s.map((x,i)=>x+v[i]),Array(g).fill(0)), N=Q*(Q-1)**(L-1), t=a.reduce((s,x)=>s+x,0);
 for(let y=0;y<g;y++){let rhs=0;
  for(let k=1;k<=g;k++)if(g%k===0&&t%k===0){let s=0,m=0;for(let i=0;i<L-1;i++){s+=a[i];if(s%k)m++}rhs+=ram(k,y)*Q*(-1)**m*(Q-1)**(L-1-m);}
  if(A[y]*g!==rhs)throw Error(JSON.stringify({g,Q,L,a,y,actual:A[y],rhs}));checks++;
 }
 if((A.every(x=>x===N/g))!==(gcd(t,g)===1))throw Error('uniform');
 if(Q>=3&&L>=3&&A.some(x=>x===0))throw Error('support');
}
return checks;
})());
```
