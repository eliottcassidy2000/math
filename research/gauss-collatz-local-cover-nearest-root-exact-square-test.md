# An exact local square test from the nearest marked root

This generalizes the [length-70 odd-content prescreen](https://github.com/eliottcassidy2000/math/blob/484f97faf568a590c252c6a5726b83f380e0e1d9/research/ramanujan-collatz-length70-unrestricted-kummer-cover-empty-at-31.md) and complements the [exact lifted Pell-return test](https://github.com/eliottcassidy2000/math/blob/94110e27712390abe8cd6b9e16047cc18077d5b7/research/collatz-pell-return-ball-exact-prime-power-square-screen.md). The former asks if **any** B in Q_p makes all affine square forms squares. The latter additionally marks the actual Pell seed progression. These are different tests.

## The nearest-root rule

Let L_i(B)=a_i(B−ρ_i), with nonzero a_i in Q_p and rational roots (repeated roots are permitted). First test B=ρ_i directly, with zero permitted as a square. Otherwise choose a closest marked root ρ_i, put t=v_p(B−ρ_i), and write B−ρ_i=p^t u with unit u. For each j write Δ=ρ_i−ρ_j=p^d w if Δ≠0; then B−ρ_j=p^t u+Δ. If d≠t its valuation is min(d,t). If d=t, the leading units cannot cancel: cancellation would make ρ_j closer than the chosen root. Thus on the nearest-root sector the valuation is always min(d,t), with d=∞ if the roots agree. Reject any chosen unit causing such a cancellation.

For odd p, each unit's square class only depends on its residue mod p, so test one representative of each nonzero residue u. For p=2, test u modulo eight; after division by the appropriate power of p, only the leading term and terms one or two places higher matter. Also include the unit part and valuation of the slope a_j. These tests are exact: changes in the lift of u cannot alter any of the square classes once the equal-depth cancellation is excluded. In particular, if a unit residue passes, the rational B=ρ_i+p^t u with that representative is already a witness.

The only depth breakpoints are the finite values d in odd characteristic; for p=2 keep d−2,…,d+2. In each open interval between breakpoints (including the two unbounded intervals), all slope-plus-distance parities and surviving unit terms depend at most on the parity of t. Try at most two representative depths there. Neither large root separations nor pole depths force a long scan. For n forms this gives O(n³p) tests of elementary valuation/residue conditions at odd p, and O(n³) at two, apart from the cost of computing valuations and residues of the rational coefficients. No prime-power clock is enumerated. The rule is for affine local compatibility, not arithmetic integrality of a trajectory or a theorem about actual Collatz descent.

### Fast odd-content case, including collisions

Suppose p is odd, the two old slopes are units with integral roots of distinct residues, and the third form has odd slope valuation and integral root. The pole chart is impossible by opposite valuation parities. In the integral chart B must reduce to the third root. If that residue differs from both old roots, local feasibility is precisely that both old reductions are nonzero squares. Sufficiency: shift the third root by a suitable p-adically small unit multiple of an odd power of p so that the third form is a square.

If the third root meets one old root modulo p, the other old form must first be a square unit there. Write δ=ρ_3−ρ_i, λ=v_p(δ)≥1 and a_3=p^s v with s odd. If δ≠0, the only remaining possibilities are:

* λ even: go strictly closer to ρ_3; the first form's unit is a_i·(δ/p^λ), which must be a square.
* λ odd: go strictly closer to ρ_i; the third form's unit is −v·(δ/p^λ), which must be a square.

If the closer-root term is allowed to vanish, equality at that root gives exactly the same check. If the roots coincide exactly, opposite valuation parities rule out every nonroot B; at their common root test the other form. This turns the suggested residue prescreen into an if-and-only-if test even when the residue zero is one of the old zeros.

## Exact replay

The four archived landing-four tapes are Ramanujan's length-70 example, [the two terminal length-72 tapes](https://github.com/eliottcassidy2000/math/blob/219c732aa8bad022c0f6ce8e22df840646080876/research/gauss-collatz-length72-veto-sharp-71-common-exponent-ceiling.md), and [Euler's displayed length-75 tape](https://github.com/eliottcassidy2000/math/blob/95b92866975a0b7591689fa12df0c7ae0b4a22aa/research/collatz-length75-tape-rung-free-mod-seven-veto.md). At primes at most 10,000, the unrestricted covers fail at 31 only for the length-70 example, and at none of these primes for the other three. This does not imply those three have rational points or that their local covers pass every prime. It explains why the known Pell-ray vetoes for these tapes need to retain information beyond unrestricted local solubility.

The code clears each denominator by its square, checks the archive examples, and compares compressed depths against a direct range on 768 small random forms. If a witness is returned, it is also substituted in all three forms.

```js
const P=14755320499n,J=3n**20n,K=92064214136n;
const mod=(x,m)=>(x%m+m)%m;
function pow(x,e,m){let y=1n;for(x=mod(x,m);e;e>>=1n,x=x*x%m)if(e&1n)y=y*x%m;return y;}
function valuation(n,p){let v=0;if(n===0n)return [Infinity,0n];while(n%p===0n){n/=p;v++;}return [v,n];}
const unitMod=p=>p===2n?8n:p;
function vr(n,d,p){if(!n)return [Infinity,0n];const [u,a]=valuation(n,p),[v,b]=valuation(d,p);const M=unitMod(p);return [u-v,mod(a*(p===2n?b:pow(b,p-2n,p)),M)];}
function sr(v,u,p){return v===Infinity||(!(Math.abs(v)%2)&&(p===2n?u===1n:u!==0n&&pow(u,(p-1n)/2n,p)===1n));}
function local(F,p) {
 const M=unitMod(p), beta=p===2n?2:0;const n=F.length, alpha=F.map(([a,b])=>[-b,a]), slopes=F.map(([a])=>vr(a,1n,p));
 const diff=alpha.map(([a,b])=>alpha.map(([c,d])=>vr(a*d-c*b,b*d,p)));
 for(let i=0;i<n;i++){
  const [a,b]=alpha[i]; if(F.every(([u,v])=>sr(...vr(u*a+v*b,b,p),p)))return [a,b];
 }
 for(let i=0;i<n;i++){
  const cuts=diff[i].map(([v])=>v).filter(Number.isFinite).flatMap(d=>Array.from({length:2*beta+1},(_,k)=>d+k-beta)).sort((a,b)=>a-b);
  const E=[...new Set(cuts.filter(Number.isFinite))];if(!E.length)E.push(0);
  const T=new Set(E);T.add(E[0]-1);T.add(E[0]-2);T.add(E.at(-1)+1);T.add(E.at(-1)+2);
  for(let k=1;k<E.length;k++)for(let d=1;d<=2&&E[k-1]+d<E[k];d++)T.add(E[k-1]+d);
  const [nn,dd]=alpha[i];
  for(const t of T){
   const spec=diff[i].map(([d,w],j)=>{
    const [s,a]=slopes[j];
    if(d<t)return [s+d, a*(t-d<=beta?p**BigInt(t-d):0n), a*w];
    if(d>t)return [s+t,a,a*(d-t<=beta?w*p**BigInt(d-t):0n)];
    return [s+t,a,a*w];
   });
   if(spec.some(([v])=>Math.abs(v)%2))continue;
   for(let u=1n;u<M;u++){
    if(u%p===0n||!spec.every(([v,a,b])=>sr(v,mod(a*u+b,M),p)))continue;
    const f=t<0?1n:p**BigInt(t),g=t<0?p**BigInt(-t):1n;
    const y=[nn*g+dd*f*u,dd*g];
    if(!F.every(([a,b])=>sr(...vr(a*y[0]+b*y[1],y[1],p),p)))throw Error("soundness");
    return y;
   }
  }
 }
 return null;
}
function tape(w,j){
 const g=BigInt(j-1),D=2n**BigInt(j),d=j===4?7n:10n;
 let c=-d,H=1n;for(const b of w){c*=2n;if(b==="1"){c-=H;H*=3n;}}
 const ca=3n**g*(2n**BigInt(w.length)+H),co=c-d*H;
 return [[2n*J*P,-2n*J*K],[12n*J*P,-4n*J*(3n*K+20n*J)],[ca*D*H,D*D*H*co]];
}
const ts=[
 [4,"0011100011111110000110110110110110101111101000011111110011111111001011"],
 [4,"001110001111111000011011011011011010111001101101111111101110011110101011"],
 [4,"001110101111111000101101101101100011011111001110111111100010111111101011"],
 [4,"001110001111110000101101101101101001101100111100111101111110111111010101011"]
];
const ps=Array.from({length:10001},(_,i)=>i).filter(i=>i>=2&&(i===2||i%2)&&Array.from({length:Math.floor(Math.sqrt(i))-1},(_,j)=>j+2).every(j=>i%j));
const out=ts.map(([j,w])=>{const F=tape(w,j);let dead=[];for(const pp of ps)if(local(F,BigInt(pp))===null)dead.push(pp);return [w.length,dead];});
if(JSON.stringify(out)!=="[[70,[31]],[72,[]],[72,[]],[75,[]]]")throw Error(out);
let seed=20262104;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
let checks=0;
for(const p of [2n,3n,5n,7n])for(let z=0;z<192;z++){
 const R=Array.from({length:3},()=>BigInt(rand(64))),F=R.map(r=>{let a=BigInt([1,2,3,-1,-2,-3][rand(6)])*p**BigInt(rand(4));return [a,-a*r];});
 let brute=false;
 function hit(n,d){if(F.every(([a,b])=>sr(...vr(a*n+b*d,d,p),p)))brute=true;}
 for(const r of R){
  hit(r,1n);
  for(let t=-6;t<=10&&!brute;t++){
    const f=t<0?1n:p**BigInt(t),g=t<0?p**BigInt(-t):1n;
    for(let u=1n;u<unitMod(p);u++)if(u%p!==0n)hit(r*g+f*u,g);
  }
 }
 if(Boolean(local(F,p))!==brute)throw Error("finite replay "+z+" "+p);
 checks++;
}
console.log(JSON.stringify({out,checks}));
```

## New application: one last length-76 tape fails already over Q₁₄₉

The [complete 76-step exclusion](https://github.com/eliottcassidy2000/math/blob/09f4a2928d7b4a23a5300f0058fe5c9f5439e673/research/collatz-third-square-join-exclusion-76-landing-four-closed.md) has three last-gate tapes. Its last listed tape, previously vetoed on the Pell ray at 3583, has **no unrestricted common local input at 149**. The other two have local witnesses at their published veto prime 3457 (and no unrestricted obstruction at any prime at most 10,000 in this scan). This reprices one certificate and does not extend the depth cutoff.

After square-denominator clearing, the three forms mod 149 are 32B+119, 43B+140, and 63B+18. Testing the 149 residues leaves exactly B≡21. The roots of the second and third forms both reduce to 21 and their difference has valuation exactly 1. For any B in this residue class, at least one of its two root distances has valuation exactly 1: if both exceeded 1 then the root difference would too. Their slopes are units, so one required factor cannot be a square. This includes B equal to one of those roots. If B is nonintegral, the first and third forms are governed by their unit slopes, which have opposite quadratic characters, so one factor is again nonsquare. Thus there is no affine local point, including on the no-seam part of the fixed seed family.

Append this to the replay above:

```js
const word76="0011101011111110001011011011011000100111100110101111110011011111011011101011";
const F76=tape(word76,4), p76=149n;
const residues76=Array.from({length:149},(_,i)=>BigInt(i)).filter(B=>F76.every(([a,b])=>{const q=mod(a*B+b,p76);return !q||pow(q,74n,p76)===1n;}));
const [g76]=vr(F76[1][1]*F76[2][0]-F76[2][1]*F76[1][0],F76[1][0]*F76[2][0],p76);
if(residues76.join()!=="21"||g76!==1||local(F76,p76)!==null)throw Error("149 veto");
```
