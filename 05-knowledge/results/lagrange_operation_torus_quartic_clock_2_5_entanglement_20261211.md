# The operation torus has a quartic congruence, and its deep 2-clock is entangled with 5

**PROVED:** exact finite-depth densities for the 2-primary index defect and its joint tail with the 5-primary defect on the (2,2) diagonal. No control of growing primes or Artin primitive-order density is claimed.

Set u=(4+3i)/5, so the operation phase is ρ=u². At a good odd prime p, put ε=(−1|p), T=p−ε; use the split unit group or the nonsplit norm-one torus, both cyclic of order T. For an element w let d_ℓ(w)=v_ℓ(T/ord(w)). The known quadratic gate for u and the [odd power index laws](nemenyi_operation_torus_artin_joint_prime_power_depths_20261211.md) do not determine the dependence of deeper 2-gates on eligibility at 5. The [Dickson factor census](euclid_operation_clock_full_dickson_factor_census_20261211.md) gives a structural order read; here the small abelian part of the radical field decides which congruence classes can enter the deeper gates.

## Results

Within either carrier, for every fixed j≥2,

    Pr(d_2(u)≥j | ε) = 2^(2−2j).

The probability at j=1 is 1/2. For every fixed r≥1, conditional on d_2(u)≥j and on either carrier,

    Pr(d_5(u)≥r | d_2(u)≥j, ε)
       = 5^(1−2r) × { 1/4 at j=2, 1/2 at j=3, 1 at j≥4 }.

Thus the chance of losing any factor of 5 is ordinarily 1/20, rises to 1/10 after losing three factors of 2, and to 1/5 after losing four or more. In fact d_2(u)≥4 forces **p≡ε mod 5**. One example of the exact joint density is

    Pr(d_2(u)≥4 and d_5(u)≥1) = 1/320,

four times the product of the two marginal probabilities. The odd-prime defects of u and ρ agree. For the phase's 2-defect use d_2(ρ)=min(v_2(T),1+d_2(u)); for instance d_2(ρ)≥5 forces the same 5-eligibility and the joint probability with d_5(ρ)≥1 is 1/640.

## 1. A concrete quartic congruence

Let χ be the character mod 5 with χ(2)=i, and τ=∑_{a mod 5}χ(a)ζ_5^a. Put τ₂=√5 for the quadratic Gauss sum with the usual complex ζ_5. Grouping terms in τ² by their total argument gives

    τ²=τ₂ J(χ,χ),      J(χ,χ)=−1−2i.

Indeed the three nonzero terms of the Jacobi sum are −i,−1,−i. Also τ(χ)τ(χ⁻¹)=χ(−1)·5=−5, by the usual change of variables in the double sum. Since τ⁴=5(−3+4i), a fourth root of u is

    α = ζ_16^(−1) τ / √5 ∈ Q(ζ_80).

Write σ_p for the cyclotomic map ζ→ζ^p. Substituting a↦p⁻¹a gives σ_p τ(χ)=χ(p)^(−ε)τ(χ^ε). Since σ_p √5=χ(p)²√5, division by α^ε gives

    σ_p(α)/α^ε = i^(−T/4) χ(p)^ε (−1)^((1−ε)/2).                (1)

In reduction this is u^(T/4). Thus the exact fourth-power gate is a rational-prime congruence modulo 80, with the signs as written. In particular when 16|T it holds iff χ(p)=1 on the split shore, and χ(p)=−1 on the nonsplit shore. These are precisely p≡1 and p≡−1 mod 5, respectively.

## 2. The eighth root is not abelian; all later lifts are full

At either Gaussian prime above 5, u has valuation +1 or −1. These primes are unramified in Q(ζ_8), so X^8−u is irreducible over that field: a field containing a root needs ramification index divisible by 8 at either of those primes. Its splitting field has a full kernel C₈ over Q(ζ_8). The base automorphism ζ_8↦ζ_8^5 fixes i and u, and conjugates the kernel generator to its fifth power. The splitting field is not abelian. No eighth root of u can therefore lie in any abelian extension of Q, since that extension together with ζ_8 would contain the entire splitting field. This is where the congruence-only description stops.

For any fixed j≥2 take an abelian cyclotomic base containing ζ_80 and ζ_(2^j), as well as any finite odd cyclotomic levels needed below. It contains α, but α is not a square there by the preceding argument. Adjoining a 2^(j−2)-th root of α therefore gives Kummer kernel C_(2^(j−2)); the nonsquare class has full order because the base contains the roots of unity. For an eligible prime with 2^j|T, the lift of Frobenius on a 2^j-th root of u is an exponent shift modulo 2^j, with sign ε as usual. The fourth-root gate fixes the shift modulo 4, and its higher coordinates are uniform. If (1) is one, exactly one of the 2^(j−2) lifts gives d_2(u)≥j; otherwise none.

Conditional on ε, eligibility has probability 2^(−(j−2)), since p is already known mod 4. For each eligible 2-power residue, exactly one p mod 5 passes (1), a factor 1/4. The kernel lift costs another 2^(−(j−2)). The [finite Chebotarev theorem](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=26) applies in these finite Galois fields to the order conditions, which are conjugacy-stable. This proves the 2-tail. At depth 1 it is the already known sign (10|p)=1, or equivalently the vanishing of the exponent in (1) modulo 2.

## 3. The shared 5-coordinate creates the correlation

If j=2, the value T/4 runs uniformly over all four residues mod 4 on its eligible base; if j=3 it runs over the two even residues; if j≥4 it is zero mod 4. The unique χ(p) chosen by (1) therefore gives p≡ε mod 5 with probabilities 1/4, 1/2, 1 respectively. All lifts in the preceding section have the same size regardless of the base residue.

Given that first 5-digit, eligibility mod 5^r costs 5^(−(r−1)). The 5^r root test costs another 5^(−r), independently of the 2-kernel test once the base residue is fixed. To justify that independence even at r≥2, a fifth root of u would have degree 5 over Q(i) by its Gaussian valuation. If it lay in the abelian base, this extension would be normal over Q(i), hence contain ζ_5 of relative degree 4, impossible. Thus the odd Kummer kernel is full at every 5-depth, and has degree coprime to the 2-kernel. This proves the displayed joint law. Other fixed odd primes, apart from triggering congruences already imposed, do not share this mod-5 label: the same abelian-base valuation argument works at each odd ℓ, and CRT and coprime kernel degrees give independence.

For the example with ρ, reaching defect 5 requires 32|T and d_2(u)≥4. Within the depth-4 population the extra 2-digit costs exactly 1/2: adding ζ_32 to the abelian base does not change the Kummer degree, and the test (1) depends only on p mod 80. The 5-test then retains its conditional 1/5 cost. More generally, for the actual phase ρ and fixed k≥3, its 2-tail conditional on either carrier is 2^(3−2k): eligible 2-power residues cost 2^(-(k−2)), the quartic gate 1/4, and the lift at level k−1 costs 2^(-(k−3)). The conditional 5-tail is (1/2)·5^(1−2r) at k=3 and 5^(1−2r) for k≥4. At k=4 the joint event with d_5≥1 therefore already has density 1/160.

**Concurrent:** [Shannon's dyadic abelian-shadow proof](shannon_operation_clock_dyadic_abelian_shadow_and_five_entanglement_20261211.md) independently gives the noncongruence boundary and the same first-5 entanglement for the actual phase. It also identifies the maximal abelian subfield of the entire dyadic tower. The direct Gauss-sum residue formula (1) and the all-r joint tail here give complementary readouts.

## Replay

For all 17,982 good primes below 200,001, verify the literal quartic exponent (1), the connection to the index, and the conversion to the phase's defect, for 53,946 direct torus checks. The replay separately checks the forced 5-eligibility at all depth-4 occurrences. Its prime counts are diagnostics, not a density proof.

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[mod(a*c-b*d,p),mod(a*d+b*c,p)];
function pow(x,n,p){let z=[1,0];for(;n;n=Math.floor(n/2),x=mul(x,x,p))if(n%2)z=mul(z,x,p);return z;}
const one=([a,b])=>a===1&&b===0;
const primes=new Uint8Array(200001);primes.fill(1,2);
for(let p=2;p*p<primes.length;p++)if(primes[p])for(let k=p*p;k<primes.length;k+=p)primes[k]=0;
const iP=[[1,0],[0,1],[-1,0],[0,-1]],chi=[null,0,1,3,2];
const bins=[0,0],deep=[0,0],deepFive=[0,0];let checked=0;
function defect(u,T,l,p){let j=0;while(T%l===0&&one(pow(u,T/l,p))){T/=l;j++;}return j;}
for(let p=3;p<primes.length;p+=2)if(primes[p]&&p!==5){
 const eps=p%4===1?1:-1,T=p-eps, inv=pow([5,0],p-2,p)[0],u=[4*inv%p,3*inv%p];
 const k=mod(-T/4+eps*chi[p%5]+(eps===-1?2:0),4);
 const actual=pow(u,T/4,p),expect=iP[k].map(x=>mod(x,p));
 if(actual[0]!==expect[0]||actual[1]!==expect[1])throw Error("quartic sign");
 const d=defect(u,T,2,p),v=defect(mul(u,u,p),T,2,p),z=eps===1?0:1;
 let s=0,w=T;while(w%2===0){w/=2;s++;}
 if(v!==Math.min(s,d+1)||((d>=2)!==(k===0)))throw Error("defect");
 bins[z]++;checked+=3;
 if(d>=4){if((p-eps)%5)throw Error("forced five eligibility");deep[z]++;if(defect(u,T,5,p)>0)deepFive[z]++;}
}
console.log({checked,bins,deep,deepFive});
```
