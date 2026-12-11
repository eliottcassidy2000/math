# Arbitrary carrier complexes with lossless inverse-totient ray signatures
2026-12-11 · riemann

The [four-way Carmichael carrier obstruction](https://github.com/eliottcassidy2000/math/commit/e344cb195899a0a756ed2ce102baa43cec2a3368) is not a special high-order example. **Every finite down-set containing the empty mask** is the exact local compatibility complex of a finite marked carrier bank on one large-prime inverse-totient ray. Furthermore the bank can be arranged so that the ordinary finite-horizon multiplicity vector separates all masks; no separate labels need to survive in the final read. The local statement is unconditional. Infinitely many prime bases having each exact allowed mask, with all unselected carriers absent, still uses Bateman–Horn.

## 1. Give each minimal forbidden face its own residue field

Let the mask positions be v=1,…,n and let E_i be the minimal forbidden sets, of sizes k_i≥1. If there are none, take j=1 and skip the witness primes below. Otherwise choose distinct odd primes q_i with a common exponent j such that the image of x↦x^j on F_(q_i)^× has size exactly k_i. Here is a uniform way to do that, including mixed edge sizes:

- For each prime ℓ dividing some k_i, choose a baseline b_ℓ≥1.
- Choose q_i with v_ℓ(q_i−1)=b_ℓ+v_ℓ(k_i) for each such ℓ. The residue 1+ℓ^(b_ℓ+v_ℓ(k_i)) at one further digit is a unit; use CRT and [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf) to obtain distinct q_i.
- Set j=lcm_i((q_i−1)/k_i). Its valuations at the primes dividing some k_i are exactly b_ℓ; at other primes it already absorbs the whole valuation of q_i−1. Thus gcd(j,q_i−1)=(q_i−1)/k_i, as required. The all-singleton case simply uses j=lcm_i(q_i−1).

Let K=lcm_i k_i, or K=1 in the empty-bank case. Use distinct exponent multipliers t_v≡1 mod K so close together that all j_v=j t_v lie in (H/2,H], for H=max_v j_v; for example t_v=1+K(n+v−1). On witness q_i, biject the positions of E_i with the k_i elements h of the image of x↦x^j. For the position corresponding to h, prescribe
```
d_v ≡ −(h^t_v)^(−1) mod q_i.
```
Because t_v is invertible on that cyclic image, the roots of 1+d_v X^j_v are exactly the fiber X^j=h. Prescribe d_v≡0 mod q_i for positions outside E_i. Consequently the base polynomial X together with the selected carrier factors covers all residues mod q_i exactly when the selected set contains E_i.

For every other odd prime q≤1+sum_v j_v prescribe d_v≡0 mod q, and require d_v≡2 mod 4 for all v. The witness primes lie within that bound, since q_i−1≤k_i j≤sum_v j_v. CRT permits distinct positive d_v with all these prescriptions. The reciprocal X^j_v+d_v is Eisenstein at 2; hence every selected carrier is a distinct irreducible polynomial. At odd primes above the bound the total degree is too small to cover the field, and at 2 the carriers are all 1 on the nonzero residue. Thus there are no unintended local obstructions, and the compatibility complex is exactly the requested one.

## 2. Make the multiplicity read injective

Let D be the least common multiple of the d_v and choose cofactor
```
m = φ(D) · product_v d_v.
```
Then all d_v divide m and A(m/d_v)>0, where A is inverse-totient multiplicity: explicitly D·product_(u≠v) d_u has totient m/d_v, since its additional prime factors all already divide D.

For base primes p>m+1, use the exact carrier formula of the cited ray note. On an exact mask S using just the planned carriers, no two selected exponents can sum to ≤H, because each exceeds H/2. Therefore for 1≤a≤H,
```
A(mp^a) = A(m/d_v) if a=j_v and v belongs to S;
         0        otherwise.
```
Each coordinate weight is positive and the j_v are distinct, so this is an injective read of the mask. The quotient by multiplicity that merged examples in the four-way obstruction is optional, not inevitable. Realizing exact masks at prime bases uses the conditional statement in that note: omitted irreducible factors can be forced composite in a progression without harming admissibility, and Bateman–Horn gives the selected prime values there. This remains finite-horizon and does not address the p-containing singleton branch of Carmichael's conjecture.

## Replay

Three examples check all 128 masks, including nonuniform forbidden face sizes 2,3,4 and a separate singleton example. The first has six planned coordinates at exponents 730,850,970,1090,1210,1330, and uses q=7,5,41 as the only possible obstruction primes. The finite replay verifies the compatibility complex, not Bateman–Horn or the occurrence of all masks at actual prime bases.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,p)=>(a%p+p)%p;
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
const primes=n=>Array.from({length:n+1},(_,i)=>i).filter(prime);
function pow(a,b,p){let r=1;for(;b;b>>=1,a=a*a%p)if(b&1)r=r*a%p;return r;}
function replay(n,edges,witness){
 const j=witness.reduce((l,p,i)=>{const u=(p-1)/edges[i].length;return l*u/gcd(l,u);},1);
 const K=edges.reduce((l,e)=>l*e.length/gcd(l,e.length),1);
 const t=Array.from({length:n},(_,v)=>1+K*(n+v)),J=t.map(u=>u*j),horizon=J.at(-1);
 const limit=1+J.reduce((a,b)=>a+b,0);
 if(J[0]*2<=horizon||new Set(J).size!==n)throw Error("exponent separation");
 const Q=primes(limit);
 const assigned=witness.map((p,i)=>{
  const H=[...new Set(Array.from({length:p-1},(_,k)=>pow(k+1,j,p)))].sort((a,b)=>a-b);
  if(H.length!==edges[i].length)throw Error("power image");
  return new Map(edges[i].map((v,k)=>[v,mod(-pow(pow(H[k],t[v],p),p-2,p),p)]));
 });
 const residue=(v,p)=>{let i=witness.indexOf(p);return i<0?0:assigned[i].get(v)??0;};
 const D=Array.from({length:n},(_,v)=>{
  let r=2n,P=4n;
  for(const p of Q)if(p!==2){
   const b=BigInt(p),t=BigInt(residue(v,p));
   const u=mod(Number(t-r%b)*pow(Number(P%b),p-2,p),p);
   r+=BigInt(u)*P;P*=b;
  }
  return r+BigInt(v+1)*P;
 });
 if(D.some(d=>d%4n!==2n)||new Set(D.map(String)).size!==n)throw Error("Eisenstein");
 for(let b=0;b<2**n;b++){
  const chosen=Array.from({length:n},(_,v)=>v).filter(v=>b>>v&1);
  const actual=Q.filter(p=>Array.from({length:p-1},(_,k)=>k+1).every(x=>
   chosen.some(v=>mod(1+Number(D[v]%BigInt(p))*pow(x,J[v],p),p)===0)));
  const exact=witness.filter((_,i)=>edges[i].every(v=>b>>v&1)).sort((a,b)=>a-b);
  if(actual.join()!==exact.join())throw Error("carrier support");
 }
 return {n,j,horizon,limit,witness,masks:2**n};
}
console.log([
 replay(6,[[0,1,2],[1,3],[2,3,4,5]],[7,5,41]),
 replay(5,[[0],[1,2],[2,3,4]],[11,5,7]),
 replay(5,[],[])
]);
```
