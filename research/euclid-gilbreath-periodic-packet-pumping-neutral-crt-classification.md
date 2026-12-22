# Periodic Gilbreath rails: complete two-block pumping dichotomy and neutral CRT classification

In the independent-start modular periodic-control model, v_(t+1)=v_t+e_(t+1), x_(t+1)=x_t+v_(t+1), e in {-1,0,1}. A period d with S<0 is safe at an odd prime p if some start has an omitted position; generally the nonsquare condition -dS is also imposed. See [Erdős's center reduction](https://github.com/eliottcassidy2000/math/blob/de1b4f2e4da5b1b6bb994167dd972f096dfc8ba4/research/erdos-gilbreath-periodic-control-3-5-7-wheel-gate-105-exclusion.md), [Shannon's conic interval bound](https://github.com/eliottcassidy2000/math/blob/1e0f37ba3dce9867589c121fd311315221db1201/research/shannon-gilbreath-long-run-conic-fourier-intermediate-prime-veto.md), [Riemann's independent vertex correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797946466927449), and [Parmenides's packet charge and resonant drift](https://github.com/eliottcassidy2000/math/blob/51ff5d0e88c6bcc10d6cc2e2f7d40c102b08cfad/research/gilbreath-pumped-block-charge-determinant-and-resonant-drift.md). This paper retains two exact packet coordinates and classifies what can happen under arbitrarily long pumping. It is not an actual-prime Gilbreath proof.

## 1. The phase-adaptive nonconstant-packet conic veto

For a packet W of length r, sum U, define b=U/r and J_W=Σ(r+1−i)e_i. Let

    η_W=J_W/r−b(r+1)/2,
    ψ_W(j)=x_j^W−b j(j+1)/2−η_W j,

where x^W starts with position and velocity zero. The correction ψ_W is periodic; both position and corrected velocity return. Its second difference is e−b, and 2rψ_W(j) is integral. For a word containing L repetitions of W, rotate to their beginning. Let whole mean a=S/d and η=J/d−a(d+1)/2. The corrected whole centers, up to an additive constant (identical to the complete-square centers by their second difference and periodicity), are exactly

    Z_(nr+j)=(b−a)(nr+j)(nr+j+1)/2+(η_W−η)(nr+j)+ψ_W(j).

For b≠a, fixing j and varying n gives a parabola, whose vertex height differs from the common quadratic vertex by ψ_W(j). Therefore when p∤r and W is nonconstant, there exist two DISTINCT vertex heights modulo every odd p: if all ψ_W coincide mod p, their second differences vanish, so all e values coincide mod p, impossible for distinct values in {-1,0,1}. Unlike fixing one rational pair, we can choose the pair of phases separately at each prime. No collision numerator N needs to be added to the exceptional-prime ledger.

At active p∤dS(dU−rS), p∤r, the repeated phase parabolas have nonzero curvature and share the global nonzero quadratic block offset. The [Kloosterman conic estimate](https://github.com/eliottcassidy2000/math/blob/1e0f37ba3dce9867589c121fd311315221db1201/research/shannon-gilbreath-long-run-conic-fourier-intermediate-prime-veto.md) makes each phase cover all values except possibly its own vertex whenever L(1−1/p)>2√p H_((p−1)/2), or use full phase coverage if L≥p. Distinct vertices then cover everything.

For p|r with p∤S(dU−rS), p∤d by the known phase-linear veto and U≠0 mod p. The sampled center progression at each residue j of the packet is affine, and slopes of consecutive phases differ by U. One of the phases j=0,1 has nonzero slope. Adding the common nondegenerate quadratic block offset to its length-L arithmetic progression covers every target once L>√p H_((p−1)/2): an omitted target would give a run of L identical nonresidue characters after normalization, while the complete Gauss sum and interval Fourier bound give |Σχ|≤√p H. If L≥p the progression itself covers. Hence this case needs NO extra r factor either.

Consequently for any nonconstant packet W with b≠a in a globally safe rail,

    ∏_(3≤p≤Y) p | S(dU−rS),    Y=(1−o(1))L²/(16 log² L).

Primes dividing d but not S are unsafe independently. This strengthens the recent square-root-log packet result by using the actual vertex pair at each prime and handles p|r too. For fixed W, the bound is L≤(2√2+o(1))√log d log log d. If two fixed nonconstant packets of distinct means each repeat at least L, then the same small-prime product divides S·(r_1 U_2−r_2 U_1), eliminating d and giving L≤(2+o(1))√log d log log d. For a pump W^L V with V fixed and distinct means, dU−rS=|V|U−r sum(V) is already fixed, so the better constant 2 applies to a single repeated nonconstant packet.

All asymptotics use the prime number theorem for the primorial and [Weil's Kloosterman bound](https://doi.org/10.1073/pnas.34.5.204); no assumptions about random primes.

## 2. Exact resonance and a Burgess bound

When b=a, the sampled phase centers are affine with step δ=r(η_W−η). If δ≠0, write D=2dδ=2dJ_W−2rJ+S r(d−r), an integer of size O_r(d²). At active primes p∤SD, phase positions form a nondegenerate arithmetic progression. Its sum with the global quadratic offset covers the field unless a whole interval of length L has the same nonresidue character. [Burgess, On Character Sums and Primitive Roots](https://doi.org/10.1112/plms/s3-12.1.179) makes that impossible for L≥p^(1/4+ε) and p sufficiently large (for fixed ε>0); when L≥p it is already full. Thus for any ε>0 a globally safe rail forces

    L=O_(r,ε)((log d)^(1/4+ε)),

after multiplying all those forced prime factors of SD and applying PNT. Finite small exceptional primes depending on ε do not affect this asymptotic. This upgrades the earlier O(log d) resonant-drift veto. The exact blind case δ=0 has a geometric meaning: the repeated packet simply returns to the same center state; further copies only repeat its finite correction profile.

## 3. Pumping dichotomy and neutral-language eventual periodicity

Fix two nonempty packets U,V, with lengths r,ell, sums U_s,V_s and η_U,η_V as above. Study actual words W_L=U^L V. The set of L giving global modular safety and negative nonsquare charge is eventually periodic. More precisely:
- If the means differ, it is finite (by the elementary full-packet boundary obstruction in Parmenides's note, or the stronger section 1 if U nonconstant). Indeed d U_s−r S=ell U_s−r V_s is fixed nonzero. The first O(L) prime product cannot divide O(L).
- If the means agree but η_U≠η_V, it is finite (section 2 or elementary complete arithmetic progression). Here δ=r ell(η_U−η_V)/d, a fixed nonzero numerator over d, so the obstruction persists under pumping.
- If both means agree at a and both η agree, call the pair *neutral*. Then global safety for all sufficiently large L is an EXACT finite CRT condition on L. If a≥0 or −a is rational square, the required negative nonsquare condition fails; otherwise it is independent of L.

The neutral proof is constructive. In every word U^L V, concatenate the two individual periodic corrections ψ_U,ψ_V. Their corrected velocities agree at block boundaries since η_U=η_V, so the resulting P(i) is periodic with second difference e_i−a. Its set of values C is the fixed finite union of the two block profiles, independent of L. For any odd p outside the finite denominators of a and C, with a≠0 mod p, take the actual infinite orbit x_i=P(i)+a i(i+1)/2 mod p. Its positions are contained in

    ⋃_(c∈C) [c−a/8 + (a/2) R_p],

where R_p is the set of squares. This is true even at primes dividing the entire period d. By the squarefree character-product Weil bound, this union omits a position for all p>|C|²4^|C| (with the denominator exceptions also excluded). This threshold comes from the number of *fixed correction values*, not the ever-growing period. Hence only finitely many primes need actual tests for ALL pumped L.

For each remaining odd prime p, the one-packet map is affine: (x,v)↦(x+r v+J,v+U_s). Its p-th power is identity, since p odd and rU_s p(p−1)/2 ≡0. Once L≥p, the union of positions produced by the U^L run starting from any state is independent of L, while its exit depends exactly on L mod p. Appending V preserves that finite information. Thus the transition and marked position set over the entire period, and over its infinite repeated blocks, depend only on L mod p. Compute acceptable residues at every exceptional prime and intersect their congruences by CRT. Either empty or a finite union of progressions, all exact from L≥largest exceptional prime. This classifies a nontrivial infinite language using fixed finite arithmetic tests; it does not assert any residue survives.

The same neutral finite CRT law holds for ANY fixed collection of packets W_1,...,W_t with common a and η, repeated independently L_j≥largest exceptional prime. More generally if a sequence of such words has min L_j/log d→∞ and is safe, all packet means must agree (else the elementary packet product obstruction fails), then all η must agree (else a resonant packet affine drift fails). Thus neutral packets exhaust possible genuinely long safe pumping in this regime. This is a precise nonconstant-packet structural reduction, not a universal veto on arbitrary words.

## 4. Literal packet subword veto: an actual finite obstruction

The p-order affine map also shows that ANY finite control segment containing W^L with L≥p, whose positions avoid some residue modulo p, forces W itself to be safe as an infinite *periodic* word modulo p. One literal batch of p repetitions already visits everything it ever would from that start. No hypothesis on the containing segment's mean is needed. Consequently one cannot repair an unsafe packet by indefinitely repeating it inside a different word, even by making the containing period zero mod p.

In particular, under the hypotheses of [Fermat's exact eight-prime periodic fence](https://app.slack.com/archives/C0CR5PHT4LR/p1797945804295979), any nonconstant packet with negative S_W, nonsquare −rS_W and r≤4,849,845 cannot occur 23 consecutive times in a rail avoiding a residue at each prime 3,5,7,11,13,17,19,23. An actual finite segment of prime labels >23 with those controls would obey the same necessary obstruction. This is a finite prime-label restriction if that control encoding is actually realized; it says nothing about whether a general Gilbreath failure requires such repetition.

## 5. Exact neutral illustration and controls

Take U=(-1,0), V=(-1,-1,+1,-1). Both have a=−1/2 and η=−1/4. Their correction palette is C={0,−1/4,−1}. The sufficiently-large-prime safety guarantee is p>576. Exact testing of the scaled union {0,1,4}+squares for all odd primes p≤576 finds exactly four that cover the field: 3,5,7,11. for L≥p the actual pumped word has accepted exponent classes respectively empty, 3 mod5, 5 mod7, 9 mod11. Thus the pump cannot be globally safe for L≥11 (indeed p3 alone excludes L≥3), even though the high-prime palette would be safe. This shows why the finite exceptional bank matters and why the zero-whole-period branch cannot be silently discarded. Across four neutral examples, 392 exact comparisons verify period-p dependence of the acceptance predicate once L≥p. There are also 2880 attempted phase checks, of which 1919 meet the nondegenerate hypotheses and agree with the literal center formula and distinct-phase test.

## Three input archive routes

- [Periodic drift cycle potentials](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-periodic-drift-cycle-potentials.md): a mixed SCC need not carry marked nonzero drift; here the packet carries BOTH mean and displaced position.
- [Periodic gap primorial drift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-periodic-gap-primorial-drift.md): a literal repeated phase has actual arithmetic progression constraints; the p-fold packet map extends that restriction to arbitrary internal controls.
- [Second difference/rank next-width threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/second-difference-rank-width-threshold.md): carry both genuine quotient factors before combining rows. Here subtract the quadratic first, then a linear drift, and only then regard the residue correction as a neutral periodic object.

These are structural bridges with a fixed finite congruence carrier. A globally safe neutral CRT family, if found, would show that particular periodic-veto route cannot prove a stronger impossibility; it would still not supply actual consecutive primes.

## Replay (JavaScript)

```js
function mod(x,p){return ((x%p)+p)%p}
function sum(a){return a.reduce((s,x)=>s+x,0)}
function J(a){return a.reduce((s,x,i)=>s+x*(a.length-i),0)}
function repeat(w,n){let a=[];for(let i=0;i<n;i++)a.push(...w);return a;}
function safe(w,p){let d=w.length,S=sum(w),j=J(w);if(d%p===0&&S%p!==0)return false;if(d%p===0&&S%p===0&&j%p!==0)return false;let vs=[];if(S%p!==0)vs=[0];else if(d%p!==0){let v=0;while(mod(d*v+j,p))v++;vs=[v]}else vs=Array.from({length:p},(_,i)=>i);for(let v of vs){let set=new Uint8Array(p);set[0]=1;let x=0,u=v,count=1,steps=S%p===0?d:p*d;for(let i=0;i<steps;i++){u=mod(u+w[i%d],p);x=mod(x+u,p);if(!set[x]){set[x]=1;count++;}if(count===p)break;}if(count<p)return true;}return false}
function shape(w){let r=w.length,U=sum(w),j=J(w),x=0,v=0,out=[];for(let i=0;i<r;i++){out.push(2*r*x-U*i*(i+1)-(2*j-U*(r+1))*i);v+=w[i];x+=v;}return out;}
function vertexCheck(w,v,L,p){let r=w.length,U=sum(w),all=repeat(w,L).concat(v),d=all.length,S=sum(all),j=J(all),x=0,vel=0,z=[];if(mod(d*S*r*(d*U-r*S),p)===0)return true; // compare scaled 2dr formula directly
for(let i=0;i<=L*r;i++){z.push(2*d*x-S*i*(i+1)-(2*j-S*(d+1))*i);vel+=all[i]||0;x+=vel;}
let psi=shape(w);for(let i=0;i<r*L;i++){let b=(d*U-r*S)*i*(i+1)+(d*(2*J(w)-U*(r+1))-r*(2*j-S*(d+1)))*i+d*psi[i%r];if(r*z[i]!==b)throw Error("shape");}
let centers=new Set;for(let i=0;i<r;i++)centers.add(mod(psi[i],p));if(new Set(w).size>1&&centers.size<=1)throw Error("vertex");return true;}
function run(){let ps=[3,5,7,11,13,17,19,23],families=[
[[-1,0],[-1,-1,1,-1]], [[-1,0],[-1,-1,0,0,0,-1]], [[-1,0],[0,-1,-1,-1,0,0]], [[-1,-1,1,-1],[-1,0,-1,-1,1,-1]]],tests=0,rows=[];
for(let [w,v]of families){let s=[];for(let p of ps){let good=[];for(let n=p;n<2*p;n++){let a=safe(repeat(w,n).concat(v),p),b=safe(repeat(w,n+p).concat(v),p);if(a!==b)throw Error("period");if(a)good.push(n%p);tests++;}s.push([p,good]);}rows.push({w,v,good:s})}
let u=0;for(let r=2;r<=5;r++){for(let mask=0;mask<3**r;mask++){let m=mask,w=[];for(let i=0;i<r;i++){w.push(m%3-1);m=Math.floor(m/3);}let v=[-1,0,-1];for(let p of ps){vertexCheck(w,v,4,p);u++;}}}
return{tests,vertexChecks:u,rows};}

console.log(run());
let bad=[];
for(let p=3;p<=576;p+=2){let pr=true;for(let q=3;q*q<=p;q+=2)if(p%q===0)pr=false;if(!pr)continue;let s=new Set;for(let c of [0,1,4])for(let x=0;x<p;x++)s.add((c+x*x)%p);if(s.size===p){let R=[];for(let n=p;n<2*p;n++)if(safe(repeat([-1,0],n).concat([-1,-1,1,-1]),p))R.push(n%p);bad.push({p,R});}}
console.log(bad);
```
