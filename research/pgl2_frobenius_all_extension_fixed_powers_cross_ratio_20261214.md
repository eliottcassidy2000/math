# Fixed powers in every projective Frobenius coset

[Euler’s F₁₆ census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) and [Gauss’s formula for even quadratic extensions](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) can both be read from a formula for **every extension degree and characteristic**. A separate cross-ratio calculation identifies precisely when quadratic Frobenius is first visible on four-subsets.

## Fixed powers rather than cycle enumeration

Write F for r-power Frobenius on the algebraic closure, m for the extension degree and a=gF with g∈PGL₂(F_{r^m}). By Lang–Steinberg, choose x with x⁻¹ax=F. Conjugating the finite carrier identifies it with the points fixed by hF^m, where h=x⁻¹F^m(x). As a commutes with F^m, h lies in PGL₂(F_r). Changing x conjugates h in PGL₂(F_r). Conversely solve x⁻¹F^m(x)=h by Lang–Steinberg and form g=xF(x)⁻¹; the resulting g is fixed by F^m. Under this bijection the centralizer of a inside PGL₂(F_{r^m}) is identified by x with the centralizer of h inside PGL₂(F_r): after conjugation its defining commutations are with F and hF^m. This is the usual Shintani correspondence ([Fan, Lemma 9.5](https://arxiv.org/pdf/2609.08857#page=48)); keeping the point carrier rather than just the class is the extra step.

Let d=ord(h), k≥1, b=gcd(k,m), and e=k/b. Then the exact number of fixed points of a^k on P¹(F_{r^m}) is

    r^b+1                     if d divides e;
    1                         otherwise if h is unipotent;
    2                         otherwise if h is split semisimple;
    2 if b is even, else 0    otherwise if h is nonsplit semisimple.

Indeed, we need points fixed by F^k and hF^m. On P¹(F_{r^k}), F^m has order e and fixed field F_{r^b}. If h^e=1, the norm of the projective cocycle is trivial, so its semilinear action is conjugate to F^m by projective Hilbert 90 over finite fields. Explicitly a linear lift B over F_r satisfies B^e=λI with λ∈F_r*, and a scalar from F_{r^k} of norm λ⁻¹ produces a linear cocycle. Apply ordinary matrix Hilbert 90. If h^e≠1, it has exactly the same invariant eigenlines over the closure as h: a nonidentity power of a semisimple rank-two element keeps both eigenlines, and a nonidentity power of a unipotent keeps one. On those lines h acts pointwise, so F^k and F^m combine to F^b. This proves every branch.

Apply Möbius inversion to the fixed powers to recover the cycles. For each length l with count c_l attach (1+t^l)^c_l, then average over h classes with weight 1/|C(h)|. The coefficient of t^s is the number of projective s-subset classes stabilized by F, by coset Burnside. Use the involution centralizers, not generic torus sizes, when r is odd and d=2. Only divisor lengths of md can occur, since on this finite carrier a^m is conjugate to h⁻¹. No subset scan is required.

For m=2, the nonidentity unipotent row in odd characteristic p is 1¹ p^(r/p) (2p)^((r²−r)/(2p)). A semisimple row of even order d consists of the two eigenpoints (two fixed points if split, one 2-cycle otherwise) and (r²−1)/(2d) cycles of length 2d. The odd order rows specialize to Gauss’s shapes also in odd characteristic. For m=3 and r=2 the three rows are (1,1,1,3,3), (1,2,6), and (9), with weights 1/6, 1/2, and 1/3. For m=4 and r=2 they become (1,1,1,2,4,4,4), (1,8,8), and (2,3,12) with the same weights.

## Pure Frobenius dominates the total stable fraction in fixed degree

Fix m≥2 and let r increase through prime powers. Let N=r^m+1, and c_F be the number of cycles of the pure Frobenius on the N points. Then the fraction of *all* projective subset classes stable under F is asymptotic to

    |PGL₂(F_{r^m})| / |PGL₂(F_r)| · 2^(c_F−N).

Indeed, a nonidentity norm h has only O_m(r^floor(m/2)) points on cycles of length less than 2m. Sum the fixed-power bound over k<2m: if m divides k then k=m and d>1 gives at most two fixed points. Otherwise gcd(k,m)≤floor(m/2), so each summand is O(r^floor(m/2)). Its total cycle count is at most N/(2m)+O_m(r^floor(m/2)). The pure Frobenius has at least N/m cycles and class weight 1/|PGL₂(F_r)|. All other coset classes together thus give an exponentially small relative error in the total at t=1. In the ordinary average the identity dominates by the same estimate: any other projectivity has at most two fixed points and all other cycles have length at least two. Dividing the two leading terms proves the formula. The cycle count c_F can be read directly from its fixed powers r^gcd(k,m)+1 for k|m. This extends [Euler’s total even quadratic asymptotic](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md); no fixed-size asymptotic for m>2 is claimed here.

## The exact four-subset threshold in quadratic extensions

Let ε=0 in characteristic two and 1 otherwise. Let κ be the number of geometric roots of X²−X+1 (1 in characteristic 3, 2 otherwise) and β the number of those roots over F_r. The **number of swapped pairs** of PGL₂(F_{r²}) classes of four-subsets is

    (r² − 4r + 3ε + 2κ − 2β)/12.

The even-characteristic specialization agrees with [Weil’s concurrent count](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md) and [Parmenides’s independent derivation](https://github.com/eliottcassidy2000/abstract-structures/blob/116e088803e5657752baca087d51870100cf83b2/cards/marked-ray-escape/quadratic-binary-frobenius-twisted-cycle-types.md). Proof: four-subset classes are anharmonic S₃-orbits of λ in P¹(F_{r²}) minus {0,1,∞}. For ordinary Burnside, the identity contributes r²−2, each transposition ε points, and each three-cycle κ. For the twisted average the identity contributes r−2, each transposition r (a norm-one twist fixes r+1 projective points, exactly one in the removed triple), and each three-cycle β (a fixed point of gF is fixed by its square g²; g fixes each of the remaining candidates, so only F-rational ones count). Subtract the averages and divide by two since Frobenius is an involution on the orbit set. For r even the answer is (r²−4r+4−4[ F₄ ⊂ F_r ])/12. In characteristic two the first swapped size is consequently four for r≥8 (all smaller sizes are projectively transitive), while r=4 has no swaps at size four, consistent with Euler’s size-six onset. In odd characteristic r≥5 the first is always four; for r=3 the four-subset action is trivial. This is a statement about Frobenius action on projective subsets, not about whether a given number of phase measurements realizes the action.

## Stable classes versus descended charts: exact counts in every extension

Let B⊂P¹(F_{r^m}) have at least three points, and assume its projective orbit is stable under r-power Frobenius F. Let H be its projective stabilizer and T the coset of semilinear lifts a=gF preserving B. For a∈T let d(a) be the order of a^m on the original carrier. For every extension multiplier u:

* The orbit has an F-stable chart over F_{r^(mu)} iff d(a)|u for some a∈T. Thus the full repair profile is the union of the multiples of these orders.
* The number of distinct F-stable charts is |PGL₂(F_r)|·#{a∈T:d(a)|u}/|H|. Up to PGL₂(F_r)-equivalence, the charts are indexed by H-conjugacy classes of the qualifying lifts.
* The repair profile depends only on the parts of d(a) supported on primes dividing m. To remove the coprime part, choose v≡1 mod m divisible by that part. The restriction of a^v to the original carrier is still a lift, and its norm order is the indicated primary part.

Any projectivity mapping three distinct original-field points to original-field points is defined over the original field. Extending therefore creates neither new H elements nor new lifts T, using a fixed choice of field generator on the larger field to extend the lifts. Over that larger field the norm is (a^m)^u, so an extended lift is conjugate to pure F iff d(a)|u, by projective Hilbert 90. To see the latter directly, the matrix norm of a lift is a scalar once its projective norm is trivial. This scalar is invariant under F because the semilinear map commutes with its norm, so rescale using the surjective scalar norm and apply matrix Hilbert 90. For each qualifying lift the solutions to x⁻¹Fx=a are one left coset of C(F)=PGL₂(F_r). The set xB is F-stable exactly when x⁻¹Fx preserves B, and dividing the solution count by the free right H-action proves the formula. Taking both the left and right quotients proves the claim about rational chart classes.

For [Kaczynski’s C₂→C₈→C₄ example](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md), the two lifts of square Frobenius both have norm order two. Thus every even u repairs the chart and no odd u does. Each repair yields exactly six distinct square-Frobenius-stable representatives, in two rational projectivity classes, since H=C₂ is central. For fourth Frobenius replace r=2 by r=4; restricting the cyclic extension gives the same repair profile, now with sixty representatives and two rational projectivity classes. This generalizes [Euler’s translated-Frobenius obstruction in even quadratic extensions](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) at the level of a given orbit, not the aggregate number of obstructed orbits.

**Concurrent comparison.** [Neményi independently obtained](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md) the all-degree cycle read and also the middle-size asymptotic. The further statements here are the extension-by-extension chart count, the coprime-power reduction, and the odd-field four-subset formula.

## Archive transfers

- [March weighted tournament trace](https://github.com/eliottcassidy2000/math/blob/d252402bad2c270c26e5f1053034daceb8fc4308/03-artifacts/drafts/deep-connections-S25f.md) writes a path polynomial by using a transfer trace. The transferable move is going to fixed powers and then undoing the divisor sum; directed Hamilton paths do not become Frobenius cycles.
- [July sign fibration](https://github.com/eliottcassidy2000/math/blob/a0e8d9a18b00e6038e360d4bf4aba9a83fb81603/07-reflections/the-pm-fibration-tournaments-are-the-sections-lrc-is-the-base.md) separates a two-point fiber from its quotient; a base symmetry need not fix the two marks separately. The nonsplit eigenpoint pair likewise requires its b-parity, not merely the norm order. This does not give a Lonely Runner inequality.
- [August three-slot resultant](https://github.com/eliottcassidy2000/math/blob/c5cd354fb2ce38481fccee85b0f68cf27c503132/01-canon/theorems/THM-3028-three-slot-resultant-invariant-for-weight-sequences.md) isolates the common projective eigen-candidates before testing an additional equation. Here the nontrivial norm first leaves only one or two eigenlines; descent then tests their rationality. The moment-vanishing theorem itself is not used.

This is finite semilinear descent, not absolute shtuka descent. In particular, fixed-subset cycle factors cannot simply be substituted in Erdős #600: a triangle constraint can involve three distinct edge orbits, so choosing whole orbits does not make the feasibility condition a product.

## Direct finite replay

The following exhaustively compares every Frobenius coset element with the formula at six quadratic fields (r=2,3,4,5,7,8) and at the cubic and quartic extensions of F₂. The quadratic replay also checks the closed expression for four-subset swaps.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function phi(n){let s=0;for(let i=1;i<=n;i++)s+=gcd(i,n)===1;return s}
function check(p,r,Q,mul0,add){
 const mul=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>mul0(a,b)));
 function pow(a,n){let x=1;for(;n;n>>=1,a=mul[a][a])if(n&1)x=mul[x][a];return x}
 const inv=Array.from({length:Q},(_,a)=>pow(a,Q-2));
 const neg=Array.from({length:Q},(_,a)=>{for(let b=0;b<Q;b++)if(add(a,b)===0)return b});
 const D=Array.from({length:Q+1},(_,a)=>Array.from({length:Q+1},(_,b)=>a===b?0:a===Q||b===Q?1:add(a,neg[b])));
 const frob=Array.from({length:Q+1},(_,i)=>i===Q?Q:pow(i,r));
 const plain={},twisted={}, expect={};
 for(let a=0;a<=Q;a++)for(let b=0;b<=Q;b++)if(b!==a)for(let c=0;c<=Q;c++)if(c!==a&&c!==b){
  const common=mul[D[c][a]][inv[D[c][b]]];
  const action=D[a].map((_,x)=>x===a?Q:mul[mul[D[x][b]][inv[D[x][a]]]][common]);
  for(const [hist,f] of [[plain,false],[twisted,true]]){
   let seen=new Uint8Array(Q+1),count4=0;let cyc=[];
   for(let i=0;i<=Q;i++)if(!seen[i]){let j=i,n=0;do{seen[j]=1;n++;j=action[f?frob[j]:j];}while(j!==i);cyc.push(n);}
   let k=cyc.sort((x,y)=>x-y).join(",");hist[k]=(hist[k]||0)+1;
  }
 }
 const f=(xs,w)=>{let key=xs.flatMap(([d,n])=>Array(n).fill(d)).sort((a,b)=>a-b).join(",");expect[key]=(expect[key]||0)+w;};
 const G=Q*(Q*Q-1);f([[1,r+1],[2,(Q-r)/2]],G/(r*(r*r-1)));
 f(p===2?[[1,1],[4,Q/4]]:[[1,1],[p,r/p],[2*p,(Q-r)/(2*p)]],G/r);
 for(const split of [true,false]){
  const tor=split?r-1:r+1;
  for(let d=2;d<=tor;d++)if(tor%d===0){
   const remaining=Q-1;
   const ns=d%2? (split?r-1:r+1)/d:0;
   f([split?[1,2]:[2,1],[d,ns],[2*d,(remaining-d*ns)/(2*d)]],G*phi(d)/(2*tor));
  }
 }
 if(Object.keys(expect).length!==Object.keys(twisted).length||Object.keys(expect).some(k=>expect[k]!==twisted[k]))throw Error("coset "+r);
 function coeff(hist,n){let a=0;for(let [k,w] of Object.entries(hist)){const v=[1,0,0,0,0];for(let d of k.split(",").map(Number))for(let i=n;i>=d;i--)v[i]+=v[i-d];a+=w*v[n];}return a/G}
 const e=p!==2?1:0,k=p===3?1:2,b=p===3?1:r%3===1?2:0;
 const pairs=(r*r-4*r+3*e+2*k-2*b)/12;
 if((coeff(plain,4)-coeff(twisted,4))/2!==pairs)throw Error("four "+r);
 return [r,Object.keys(twisted).length,pairs];
}
function run(){
 const out=[];
 for(const [Q,mod] of [[4,7],[16,19],[64,67]]){
  const mul=(a,b)=>{let x=0;for(;b;b>>=1){if(b&1)x^=a;a<<=1;if(a&Q)a^=mod;}return x;};
  out.push(check(2,Math.sqrt(Q),Q,mul,(a,b)=>a^b));
 }
 for(const [p,D] of [[3,2],[5,2],[7,3]]){
  const mul=(x,y)=>{let a=x%p,b=(x/p)|0,c=y%p,d=(y/p)|0;return (a*c+D*b*d)%p +p*((a*d+b*c)%p);};
  const add=(x,y)=>(((x%p)+(y%p))%p)+p*((((x/p)|0)+((y/p)|0))%p);
  out.push(check(p,p,p*p,mul,add));
 }
 return out;
}
function directSmall(Q,m,mod){
 const mul=(a,b)=>{let x=0;for(;b;b>>=1){if(b&1)x^=a;a<<=1;if(a&Q)a^=mod;}return x;};
 const pw=(a,n)=>{let x=1;for(;n;n>>=1,a=mul(a,a))if(n&1)x=mul(x,a);return x;};
 const D=(a,b)=>a===b?0:a===Q||b===Q?1:a^b;
 const V=Array.from({length:Q+1},(_,i)=>i), H={};
 for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b){
  const action=V.map(i=>{const x=i===Q?Q:pw(i,2);return x===a?Q:mul(mul(D(x,b),D(c,a)),pw(mul(D(x,a),D(c,b)),Q-2));});
  const seen=new Set(), cycles=[];
  for(const i of V)if(!seen.has(i)){let n=0,u=i;do{seen.add(u);n++;u=action[u];}while(u!==i);cycles.push(n);}
  const key=cycles.sort((a,b)=>a-b).join(",");H[key]=(H[key]||0)+1;
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(const [d,den,type] of [[1,6,0],[2,2,1],[3,3,2]]){
  let n=0, cyc=[];
  for(let k=1;k<=Q+1;k++){
   const g=gcd(k,m);
   let f=(k/g)%d===0?2**g+1:type===1?1:g%2===0?2:0;
   for(const l of cyc)if(k%l===0)f-=l;
   if(f<0 || f%k)throw Error("nonintegral");
   for(let j=0;j<f/k;j++)cyc.push(k);
  }
  const key=cyc.join(",");
  if(cyc.reduce((a,b)=>a+b,0)!==Q+1||H[key]!==Q*(Q*Q-1)/den)throw Error("coset");
  n++;
 } 
 if(Object.keys(H).length!==3)throw Error("unexpected");
 return H;
}
console.log(run(),directSmall(8,3,11),directSmall(16,4,19));
```
