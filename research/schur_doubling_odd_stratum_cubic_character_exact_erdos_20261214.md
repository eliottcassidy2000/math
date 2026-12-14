# A cubic character exactly decides perfect Schur packing on each odd doubling stratum

**Theorem.** Let d>1 be odd and ord_d(2) odd. Write Q_d=(Z/d)^×/⟨2⟩. Its classes can be partitioned into triples of distinct classes admitting representatives A+B=C if and only if 3 divides |Q_d|. Moreover one seed, the triple (1,B,1+B), and simultaneous multiplication by one index-three subgroup of Q_d suffice.

This extends [mixed-prime lifting from good primes](https://github.com/eliottcassidy2000/math/blob/1ab02759b9397772385581746e1c7b3b43b4c429/research/satake_mixed_prime_schur_orbit_lift_and_delayed_doubling_20261214.md) and the [six-class root-of-unity packets](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe). The earlier packet needs 3 not to divide the order of 2; the character criterion does not.

## Character transversal

Necessity is cardinality. Conversely an abelian group with order divisible by three has a character χ onto the cube roots of unity; take one on Q_d and pull it back to units. Because 3 does not divide d (the order mod 3 is two), all local cubic characters factor through mod p rather than mod p^a. Write χ=∏χ_p by CRT.

There is an active prime p≥19: only primes 1 mod 3 can be active, and among those below 19, p=13 has even doubling order while p=7 alone would give χ(2)≠1, as the kernel of its cubic character is {±1}. Fix such an active p. At all other primes prescribe B≡1; this makes B and 1+B units there with respective local values 1 and χ_q(2). At p prescribe χ_p(B)=ω and χ_p(1+B)=ω²/∏_(q≠p)χ_q(2), where ω is a primitive cube root of unity. These two prescriptions are possible by the following elementary estimate.

For a nontrivial cubic character ψ on F_p and arbitrary cube roots α,β, the number of x with ψ(x)=α and ψ(1+x)=β is at least
```
(p - 8 - 2 sqrt(p))/9  > 0   (p >= 19).
```
Indeed, expand the two class indicators as 3-term character projectors, extending even the principal character by zero at 0. The constant pair contributes p−2. Four terms with one principal factor, and two opposite-character terms, each have magnitude one. The two equal nonprincipal terms have magnitude sqrt(p), by the classical Jacobi-sum identity (e.g. [Evans, Gauss and Jacobi sums](https://www.ams.org/mcom/1983-40-162/S0025-5718-1983-0689481-4/S0025-5718-1983-0689481-4.pdf)). To see this magnitude directly, when ψ² is nonprincipal the Gauss sum identity G(ψ)^2=J(ψ,ψ)G(ψ²) follows by grouping pairs by their sum, and |G(ψ)|²=p follows by summing over the ratio of the two nonzero arguments. Replacing x by −x adds no factor since ψ(−1)=1. The triangle inequality gives the displayed bound.

CRT gives a B with χ(B)=ω and χ(1+B)=ω². Multiplying (1,B,1+B) by every class of ker χ meets each of the three character fibers once per kernel class. Distinct triples cannot overlap. This proves the theorem regardless of local order growth.

## Consequences and limits

* At p=919, ord_p(2)=153 and |Q_p|=6. The primitive cube roots already lie in the doubling subgroup, so the elementary cube-root packets do not apply. The cubic character still splits the six classes.
* At d=511=7·73, the local orders are 3 and 9 and the local quotient sizes are 2 and 8. Neither prime has its own perfect packing. The mixed quotient has 48 classes and packs into 16 triples from the seed 1+9=10. The cubic character uses the relative CRT phase, not the lift of either prime's match.
* For terminal gcd g, any odd additive-order stratum d with 3|φ(d)/ord_d(2) contributes all its classes to the [short-hop theorem](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f). If every odd stratum satisfies it, this recovers the exact three/four-hop count (m+1)/2−O(g)/6. In general this certifies the sum of the covered strata; triples crossing strata may improve it. No converse for arbitrary cross-stratum packing is claimed.

## Replay

Checks each qualifying odd d≤3001 by finding a cubic character, a seed and a full partition in the literal doubling quotient. Touches 41 moduli, including the two new examples above.
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(a,b,n){let r=1;for(;b;b=b>>1,a=a*a%n)if(b&1)r=r*a%n;return r}
function lattice(n){
 const cid=Array(n).fill(-1);let reps=[];
 for(let a=1;a<n;a++)if(gcd(a,n)===1&&cid[a]<0){
  const i=reps.length;reps.push(a);for(let b=a;cid[b]<0;b=2*b%n)cid[b]=i;
 }return [cid,reps];
}
const rows=[];
for(let n=3;n<=3001;n+=2){
 if(n%3===0)continue;
 let h=1,p=2%n;while(p!==1){p=2*p%n;h++;}
 if(h%2===0)continue;
 const [cid,reps]=lattice(n);
 if(reps.length%3)continue;
 let p0=0, c;
 for(let f=7;f<=n;f+=6)if(n%f===0&&Array.from({length:Math.floor(Math.sqrt(f))-1},(_,i)=>i+2).every(b=>f%b)){
  const w=Array.from({length:f},(_,i)=>pow(i,(f-1)/3,f)).find(x=>x>1);
  const t=a=>[1,w,w*w%f].indexOf(pow(a%f,(f-1)/3,f));
  const u=t(2);
  if(u===0){p0=f;c=t;break;}
  if(p0){
   const t0=c,u0=t0(2);
   p0=f;c=a=>(u*t0(a)+(3-u0)*t(a))%3;break;
  }else{p0=f;c=t;}
 }
 if(!p0||c(2)!==0)throw Error('character '+n);
 const target=Array.from({length:n-2},(_,i)=>i+1).find(b=>gcd(b*(1+b),n)===1&&c(b)===1&&c(b+1)===2);
 if(!target)throw Error('witness '+n);
 const seen=new Set;
 for(const k of reps.filter(k=>c(k)===0))for(const z of [k,k*target%n,k*(target+1)%n]){
  if(cid[z]<0||seen.has(cid[z]))throw Error('packing '+n);seen.add(cid[z]);
 }
 if(seen.size!==reps.length)throw Error('coverage '+n);
 rows.push([n,h,reps.length,target]);
}
text({checked:rows.length,examples:rows.filter(x=>[31,127,511,217,919].includes(x[0]))});
```

## Exact prime density of perfect odd strata

The prime strata satisfying this theorem have relative natural density **7/144** among the primes. This sharpens the [1/32 subfamily from literal cube-root packets](https://github.com/eliottcassidy2000/math/commit/3da4ea61f3bbbca02a4cd97811fa1b1b9fa2d7b7), which further imposed p≡7 mod 8 and excluded order divisible by three.

For a prime p, divisibility of |Q_p| by three is equivalent to p≡1 mod 3 with 2 a cube mod p, exactly complete splitting in E=Q(ζ₃, 2^(1/3)), of degree six. For j=v₂(p−1), odd doubling order means complete splitting in K_j=Q(ζ_(2^j), 2^(1/2^j)) but not in L_j=K_j(ζ_(2^(j+1))). Both fields are Galois of 2-power degree, unramified outside 2. Each intersects E trivially: the intersection is Galois and has degree dividing both six and a power of two; the only possible quadratic subfield of E is Q(√−3), ramified at 3. Thus the Chebotarev density on exact j is 1/6 of the original odd-order density on exact j. Summing is justified because the tail j≥J is contained in p≡1 mod 2^J, whose relative natural density tends to zero. The odd-order densities sum to the classical Hasse value 7/24 (see [Moree's computation with these fields](https://guests.mpim-bonn.mpg.de/moree/surva.pdf#page=23)). Multiplying by 1/6 gives 7/144.
