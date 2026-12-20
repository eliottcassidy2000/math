# The Riesel–obstinate wheel has a finite marked normalizer ladder

The archived [Zsigmondy wheel census](https://github.com/eliottcassidy2000/math/blob/9564c746c187d2a84f5e98da0ae8251d6b076536/05-knowledge/results/wheels_spine14_shield_20261116/WHEELS2.md) identifies the period-24 wheel in [Erdős's 1950 obstinate-number proof](https://www.renyi.hu/~p_erdos/1950-07.pdf#page=2). Here is a structural extension: the 48 labelled covers form one affine orbit. A point stabilizer is a Klein four group. Its normalizer tower **in the labelled wheel's affine group** has orders **4 → 48 → 96 → 192**, then stops. Its *intrinsic* automorphism sequence has orders **4 → 6 → 6**, and is not that normalizer tower. The distinction matters for the supplied genuinely divergent automorphism tower.

## Exact covering and arithmetic transport

Order the six prime labels as (3,7,5,17,13,241), with doubling periods (2,3,4,8,12,24). A tuple of residue phases r assigns one congruence class to each prime. Consider CRT on exponent index n as (n mod 8, n mod 3). The three dyadic congruences have total measure 7/8. Every dyadic fiber they miss needs the modulus-24 singleton, since the modulus-3 and modulus-12 classes can supply at most two of the three odd coordinates. Thus exactly one dyadic fiber is missed. The dyadic classes must partition its complement; their residues are obtained uniquely by following the missing leaf down the binary tree and taking its three sibling branches. On the missing fiber, the modulus-3 phase chooses one of three colors, the modulus-12 phase chooses one of the other two (and must match the dyadic coordinate mod 4), and the modulus-24 phase supplies the last color. Hence there are 8·3·2=48 covers.

If an odd k has k ≡ 2^{r_p} (mod p), subtracting 2^n reads the class r_p, while testing k·2^n−1 reads the reflected class −r_p (mod d_p). Both cover every exponent n. To conclude obstinacy, rule out a remainder **equal to** its marked prime, not just lack of coprimality. An exceptional equality k=p+2^n would force p+2^n ≡ 2^{r_q} (mod q) at all six labels. The finite replay below checks all n mod 24 for every possible marked p in every tuple and finds no equality. The smallest positive odd representative of the 48 CRT classes is 509203, already larger than 241, so on the multiplicative side the named factor is always proper for n≥1. The CRT modulus for the odd representatives is 11,184,810. This independently reproduces the common arithmetic families in [Shannon's reciprocal calculation](https://github.com/eliottcassidy2000/math/blob/91509568aaf06eff5a884decb55a5a0798c88879/research/shannon-riesel-obstinate-reciprocal-dihedral-divergent-towers.md); it does not prove that 509203 is the least unrestricted Riesel number.

## Affine stabilizer and both towers

Use A = Aff(Z/24), consisting of n ↦ an+b for units a mod 24. Its order is 8·24=192. For Erdős's tuple (0,0,1,3,7,23) in the stated prime order, the stabilizer consists of (a,b)=(1,0),(7,6),(13,12),(19,18). This follows by solving ar_i+b ≡ r_i (mod d_i) at all six labelled residues. Therefore its orbit already contains 192/4=48 different tuples, so it is the entire covering family.

With recentered exponent y=n+1 the stabilizer H consists of scalars a ≡ 1 mod 6 and no translations. Conjugating (h,0) by (a,b) changes its translation to (1−h)b. For h in H, all 1−h are multiples of 6, and one equals −6, so its normalizer is the set of all units with translation in 4Z/24. For the latter subgroup, the same calculation for all odd units forces translations in 2Z/24, because 1−7=−6 has valuation one at 2. Normalizing the even-translation group imposes no further restriction (all units are odd). This proves the displayed ladder without relying on orbit enumeration. The chain of labelled phase quotients has **48 → 4 → 2 → 1** states. By contrast all nonidentity elements of H have order two, so Aut(H) ≅ GL₂(F₂) ≅ S₃, and Aut(S₃) ≅ S₃. Neither tower provides a new Riesel phase beyond the finite cover.

The user's [divergence manuscript, §§2 and 9](https://github.com/kr1staps237/Automorphism-Towers/blob/e932089df4b9e812a079f489e3b72d45b6f02b06/Divergence.pdf) explicitly allows any four distinct odd primes in its stable affine factors. Its initial seed includes **four copies of C₂**, not a cyclic C₂₄; the typography is easy to misread. Taking four of the wheel's six primes gives fifteen instances of that substitution, conditional only on the manuscript's proof. In this particular period-24 alphabet the best quartet covers exactly **22 of 24** phases, and a census gives exactly four maximizing quartets, written in increasing order:
```
{3,5,7,13}, {3,5,7,17}, {3,5,13,17}, {3,5,17,241}.
```
The tower can diverge despite a literal two-phase deficit. This separates loss of marks in the group's conjugation maps from loss of witness support in the covering problem. The paper attributes divergence to the recurrent central module of a semidirect product, not to periodic coverage.

## What actually transfers to the elliptic paper

There is an exact local-trace comparison. On the permutation representation of the finite affine factor on F_p, the scalar map x ↦ ux has trace 1 for u≠1 and p for u=1. On the reduced representation (remove the constants), the trace divided by p−1 is the indicator of u=1. Consequently the Riesel covering multiplicity is a sum of normalized reduced traces for the *same named exponent n*, using u=k·2^n; replacing k by its reciprocal gives the obstinate phase. Equivalently each indicator is the finite cyclic character projector (1/d)Σ_j exp(2πij(n−r)/d). Every full cover has exactly 16 phases with multiplicity one and 8 with multiplicity two. It is essential not to average each prime's phase separately: the total mass 32 does not, by itself, exclude an uncovered exponent.

The supplied [elliptic RH manuscript, §§1.1–1.2](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf) likewise keeps local iterates: at a good prime its unit-normalized symmetric-power trace is Σ_{j=0}^m z_p^{m−2j} with z_p=π_p/√p. The exact analogy is the use of character sums on a single marked phase. A Riesel projector is nonnegative and singles out a finite residue class; the elliptic traces need signed cancellation across different primes and prime powers. A finite orbit, a positivity count or a diverging automorphism tower supplies **none** of the manuscript's global height comparison. Its [formalization guide](https://github.com/openai/math/blob/main/lean/docs/386.md) lists the m=1 elliptic RH in scope and explicitly excludes higher symmetric powers. This note relates methods and does not independently verify either manuscript's global conclusion.

The archive path is [the period-24 covering census](https://github.com/eliottcassidy2000/math/blob/9564c746c187d2a84f5e98da0ae8251d6b076536/05-knowledge/results/wheels_spine14_shield_20261116/WHEELS2.md), [the marked tournament-count Riesel rays](https://github.com/eliottcassidy2000/math/blob/b0bb58fbc214e9cfa3290bf72f0aa7c0f755c7d2/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md) (where a certified divisor still needs a quotient witness), and [the marked automorphism spine ledger](https://github.com/eliottcassidy2000/math/blob/3fb0f215b9642285ae4451242e67a9c52e78ef15/research/fermat-marked-automorphism-tower-height-spine-independence-polynomial.md) (where abstract rank does not retain a parked type).

## Replay

```js
const p=[3,7,5,17,13,241], d=[2,3,4,8,12,24], mod=(a,m=24)=>(a%m+m)%m;
function pow(a,n,p){let r=1;while(n--)r=r*a%p;return r;}
const masks=d.map(q=>Array.from({length:q},(_,r)=>{
 let a=0;for(let n=r;n<24;n+=q)a|=1<<n;return a;
}));
const U=[1,5,7,11,13,17,19,23], all=U.flatMap(a=>Array.from({length:24},(_,b)=>[a,b]));
const bits=x=>{let b=0;for(;x;x&=x-1)b++;return b;};
const r=[0,0,1,3,7,23], M=p.reduce((a,b)=>a*b,1),v=[];
let least=Infinity, failures=0;
function allCovers(R,C){
 if(R.length===6){if(C!==0xffffff)return;v.push(R);let t=0;
  for(let j=0;j<6;j++){const q=p[j],u=M/q;t=mod(t+u*mod(pow(2,R[j],q)*pow(u%q,q-2,q),q),M);}
  least=Math.min(least,t%2?t:t+M);
  for(let j=0;j<6;j++)for(let n=0;n<24;n++)
   if(n%d[j]===R[j]&&p.every((q,i)=>(p[j]+pow(2,n,q))%q===pow(2,R[i],q)))failures++;
  const m=Array.from({length:24},(_,n)=>d.reduce((a,q,i)=>a+Number(n%q===R[i]),0));
  if(m.filter(x=>x===1).length!==16||m.filter(x=>x===2).length!==8)throw Error("multiplicity");
  return;
 }
 masks[R.length].forEach((a,i)=>allCovers([...R,i],C|a));
}
allCovers([],0);
const orbit=new Set(all.map(([a,b])=>r.map((t,i)=>mod(a*t+b,d[i])).join()));
const f=([a,b],[c,d])=>[mod(a*c),mod(a*d+b)], inv=([a,b])=>[a,mod(-a*b)], index=([a,b])=>a*24+b;
let H=all.filter(([a,b])=>r.every((t,i)=>mod(a*t+b,d[i])===t)), tower=[];
while(true){const old=new Set(H.map(index));tower.push(H.length);
 const K=all.filter(g=>H.every(h=>old.has(index(f(f(g,h),inv(g))))));
 if(K.length===H.length)break;H=K;
}
const quartets=[];
for(let s=0;s<64;s++)if(bits(s)===4){
 const ids=p.map((_,i)=>i).filter(i=>s>>i&1);let best=0;
 function four(j,C){if(j===4){best=Math.max(best,bits(C));return;}for(const x of masks[ids[j]])four(j+1,C|x);}
 four(0,0);quartets.push([ids.map(i=>p[i]).sort((a,b)=>a-b).join(),best]);
}
const tops=quartets.filter(x=>x[1]===22).map(x=>x[0]).sort().join(";");
if(v.length!==48||v.some(r=>!orbit.has(r.join()))||least!==509203||failures||2*M!==11184810||
 tower.join()!=="4,48,96,192"||Math.max(...quartets.map(x=>x[1]))!==22||
 tops!=="3,5,13,17;3,5,17,241;3,5,7,13;3,5,7,17")throw Error("census");
```
