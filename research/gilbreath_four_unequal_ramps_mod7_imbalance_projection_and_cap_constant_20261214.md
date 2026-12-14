# The mod-7 imbalance veto sharpens the four-ramp cap bound

Take two complete unit-floor mountains with peaks b,c, and append half-gaps 1,5 after omitting each mountain's closing 1, as in [Hardy's unequal-peak template](https://github.com/eliottcassidy2000/math/blob/335fb2ce43400936594d5133d6ca2d52fba1121e/research/hardy_gilbreath_four_unequal_ramps_uniform_near_double_cap_20261214.md). Impose b²+c²−z²=1 and let h=b−c. Work with the **full** quadratic images on each odd wheel, plus the hot endpoint.

**Exact projected local condition:** for a fixed integer h, there are feasible p-adic peak phases separately at every prime p if and only if
```
h mod 7 belongs to {0,2,3,4,5}.
```
This is a local projection, not an assertion that one integer peak pair realizes all the local choices. For any sufficiently large actual b,c in this template, h=±1 mod 7 is necessarily excluded: those mountains are long enough to exhaust the full mod-7 images.

**Cap-count consequence:** With B=2X, N≤X≤2N and 4≤D≤N/2, the number of caps in this template that are wheel-admissible with deficit at most D is at most
```
(11 C/168) D² log D + O(D²),   C=L(1,χ₈)/ζ(2).
```
This reduces the pre-wheel leading upper constant C/12 by the exact factor 11/14. Other restrictions or overlaps could reduce actual cap coverage further. It does not concern fifth ramps, nor occurrence on consecutive primes.

## The marked wheel test

Set A={i(i+1):i∈F_p}, F={−i(i+1):i∈F_p}, P_b=2b²−2 and V_b=A∪(2b²+F). The residue union is
```
V_b ∪ (P_b + V_c) ∪ {2b²+2c²+8}.
```
For p=7 the passing ordered (b,c) residues are
```
(1,1),(1,3),(1,4),(1,6),(3,1),(3,6),
(4,1),(4,6),(6,1),(6,3),(6,4),(6,6).
```
Every passing h has a nonsingular solution in the variables (s,z), where s=b+c and s²−2z²=2−h². An exhaustive scan of the 171 odd primes up to 1024 finds no other projected veto, and for each passing h certifies a nonsingular solution. The supplied replay also computes the actual offsets rather than the complete-image formula for the first five odd primes and confirms the same projection.

At any odd p>1024 the norm equation has a nonsingular solution for each h: when 2−h²≠0, use surjectivity of the norm on the quadratic field if 2 is nonsquare, or the split product if it is square. If 2−h²=0, necessarily 2 is square, so take a nonzero point on a split line. The four old images then have a hole after the appended point by the [complete character bound in the unequal-peak construction](https://github.com/eliottcassidy2000/math/blob/335fb2ce43400936594d5133d6ca2d52fba1121e/research/hardy_gilbreath_four_unequal_ramps_uniform_near_double_cap_20261214.md): the opposed center differences are guarded by 5 or by 4b²+1, 4c²+1, 4z²+1. Hensel lifting applies with fixed h to the nonzero gradient in (s,z), preserving the residue holes. At 2 the offsets are all even. To solve the norm with s≡h mod 2, if h is odd set z=0 and take a 2-adic square root s of 2−h²≡1 mod 8. If h≡2 mod 4 set s=0, and if h≡0 mod 4 set s=2; in both cases (s²+h²−2)/2≡1 mod 8 has an odd square root z.

## Applying the right phase mass

The [marked imbalance mean](https://github.com/eliottcassidy2000/math/blob/35ab5c14620312ab180577b224f6192d301a4298/research/gilbreath_unequal_ramp_ramified_norm_mean_and_cap_constant_20261214.md) gives weight 13/8 at each mod-7 root of h²=2 and 3/4 at each of the five nonroots. The veto removes two *nonroots*, so it removes 2(3/4)/7=3/14 of the leading ideal budget, not 2/7. The two retained root phases still dominate the per-phase count. Applying the same interval weighting and one-generator-per-band bound gives the displayed constant. The [unit quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/imbalance-phase-ideal-weights.md) sets the marked mass; [prime-ending flow](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation) keeps local existence separate from a realized prime tape; [radial band filtering](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/radial-band-filter) motivates projecting to h before counting intervals.

## Replay

```js
function wheel(){
  const primes=[];
  for(let p=2;p<=1024;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
  function phase(p){
   const mod=x=>(x%p+p)%p, raw=1n<<BigInt(p), full=raw-1n;
   const rot=(v,i)=>((v<<BigInt(i))|(v>>BigInt(p-i)))&full;
   const bit=Array.from({length:p},(_,i)=>1n<<BigInt(i));
   let A=0n,F=0n;
   const sq=new Set();
   for(let i=0;i<p;i++){A|=bit[mod(i*(i+1))];F|=bit[mod(-i*(i+1))];sq.add(mod(i*i));}
   const bs=Array.from({length:p},(_,i)=>mod(2*i*i));
   const P=bs.map(x=>mod(x-2));
   const V=bs.map(x=>A|rot(F,x));
   const good=[], singular=[];
   for(let h=0;h<p;h++){
    let ok=false, any=false;
    for(let b=0;b<p;b++){
     const c=mod(b-h),z2=mod(b*b+c*c-1);
     if(!sq.has(z2))continue;
     if((V[b]|rot(V[c],P[b])|bit[mod(bs[b]+bs[c]+8)])===full)continue;
     any=true;
     if(z2!==0||mod(b+c)!==0){ok=true;break;}
    }
    if(any)good.push(h);
    if(any&&!ok)singular.push(h);
   }
   return [p,good,singular];
  }
  const rows=primes.slice(1).map(phase);
  return {n:rows.length,exceptions:rows.filter(([p,H,S])=>p!==H.length||S.length),raw:rows.filter(([p])=>p<=13)};
}
function direct(){
  function direct(b,c,p){
   const g=[];for(const B of [b,c]){for(let j=1;j<=B;j++)g.push(j);for(let j=B-1;j>=2;j--)g.push(j);}
   g.push(1,5);
   let s=0;const U=new Set([0]);for(const x of g){s=(s+2*x)%p;U.add(s);}
   return U.size<p;
  }
  const test=[];
  for(const p of [3,5,7,11,13]){
   const h=new Set(), mod=x=>(x%p+p)%p, S=new Set(Array.from({length:p},(_,i)=>mod(i*i)));
   for(let b=p;b<2*p;b++)for(let c=p;c<2*p;c++){
    if(S.has(mod(b*b+c*c-1)) && direct(b,c,p))h.add(mod(b-c));
   }
   test.push([p,[...h].sort((a,b)=>a-b)]);
  }
  return test;
}
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error([a,b]);};
const w=wheel();eq(w.n,171);eq(w.exceptions,[[7,[0,2,3,4,5],[]]]);
eq(direct(),w.raw.map(([p,H])=>[p,H]));
```
