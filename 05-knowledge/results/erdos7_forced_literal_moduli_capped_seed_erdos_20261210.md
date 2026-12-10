# Erdős #7: literal compulsory moduli in the shallow capped branch

**Later refinement.** The branch with exponents at most one at all four primes 7, 11, 13 and 17 is [now excluded entirely](erdos7_exclude_square_cap_through_17_erdos_20261210.md). The broader conclusion for caps at only 7, 11 and 13 remains as stated.

**PROVED, conditional, FINITE-EXACT certificate.** In a hypothetical finite distinct odd cover with period \(Q\), suppose \(v_3(Q)\le2,\ v_5(Q)\le1\). If \(49,121,169\nmid Q\) individually (each prime has exponent at most one), the **moduli 7, 21, and 63 themselves** must occur; this is stronger than their dividing \(Q\). If also \(289\nmid Q\), the following 22 actual moduli must occur:

| Largest prime | Compulsory moduli |
|---:|:---|
| 7 | 7, 21, 63, 35, 105, 315 |
| 11 | 11, 33, 99, 55, 165 |
| 13 | 13, 39, 117, 65, 195 |
| 17 | 17, 51, 153 |
| 19 | 19, 57 |
| 23 | 23 |

Other primes, as well as exponents at primes \(\ge19\), are unrestricted. This does not settle [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7). See also the [early-square restriction](erdos7_forced_early_square_shallow_erdos_20261210.md) and [Dai–Li–Li–Yi](https://arxiv.org/html/2611.15110v1).

## Remove one actual modulus, not its prime

Normalize the \(9\times5\) seed as in the [capped-stage proof](erdos7_forced_early_square_shallow_erdos_20261210.md): only pure seed moduli can be added or moved, so this cannot erase the hypothesis that \(pd\) is missing for \(p\ge7,\ d\in\{1,3,9,5,15,45\}\).

At stage \(p\), condition on the earlier-prime comparison exponent vector. In every low tier the upper weight \(Z\) is the earlier divisor count times the (possibly capped) geometric sum of \(p\)-powers. If modulus \(pd\) is absent, exactly one item of weight \(1/p\) is unavailable in that tier's upper list: the earlier-prime divisor 1, the current exponent 1, the low multiplier \(d\). Thus in that tier we may use \(Z-1/p\), leaving every other tier cap unchanged. This reduced cap is nonnegative. Do **not** remove \(p\) from the future comparison product, or change any later allowed \(p\)-exponent. A different modulus with a larger \(p\)-power may still be present.

Use the [73-line unequal-cap frontier](erdos7_unequal_cap_hinge_frontier_erdos_20261210.md). A line \((n,k,u_3,u_9,u_5,u_{15},u_{45})\) contributes
\[
 \frac{(k+\sum_j u_j)Z-k\delta_p-\tau_d/p}{n},
 \qquad
 \tau_1=k,\quad \tau_d=u_d\ (d>1).
\]
The maximum is exact for the relaxed tier caps; no assumption links the maximizing placements at different \(p\). This correction is applied only to the downward-rounded kept comparison masses. The previous first/third moment upper bound for the omitted paths remains valid unchanged. In particular, subtracting the loss in the **kept** upper score leaves a certified total upper loss even when omitted comparison states exist.

## Reproducible exact bounds

Use the same thresholds \(0.28,0.33,0.34,0.40\) with breakpoints \(25,100,2000\) through \(Y=300000\), and \(1/2\) later. The prime sieve gives \(b=\pi(Y)-1=25996\). In the earlier Rosser tail lemma we can use \(\ell=10<\log b\) (check \((11/4)^{10}<b\)). The denominator of the cubic tail factor is then \(b^2\,10^2(20-12)\). No term beyond the finite table goes unpaid.

For each specified list of capped primes, the replay makes a single baseline probability pass. At any marked stage it calculates, in parallel, the six alternative kept scores obtained by deleting a single tier item. The exact total bound for a deletion is the common baseline minus the corresponding upward-rounded kept-score difference. The unmodified baseline for caps through 17 exceeds one; what is excluded is each displayed absence **individually**, not that capped branch itself. For example absence of 153 gives a bound below 0.999940; absence of 23 gives one below 0.999920. The code checks the exact integers, not these displayed decimals.

Run in Node.js:

```js
const A=[[1,0,0,0,0,0,0],[16,1,1,1,1,1,1],[16,2,2,1,2,2,1],[16,2,2,2,1,1,1],[16,3,3,1,3,3,1],[16,3,3,2,2,2,1],[16,3,3,3,1,1,1],[17,4,4,4,1,1,1],[16,4,3,1,4,3,1],[16,4,4,2,3,3,1],[16,4,4,3,2,2,1],[16,4,4,4,1,1,1],[17,5,5,4,2,2,1],[16,5,3,1,5,3,1],[16,5,4,2,4,3,1],[16,5,5,3,3,3,1],[16,5,5,4,2,2,1],[17,6,6,4,3,3,1],[16,6,4,2,5,3,1],[16,6,5,3,4,3,1],[16,6,5,4,3,2,1],[16,6,6,3,3,3,1],[16,6,6,4,2,2,1],[17,7,6,4,4,3,1],[17,7,7,4,3,3,1],[16,7,4,4,4,3,1],[16,7,5,3,5,3,1],[16,7,5,4,4,2,1],[16,7,6,3,4,3,1],[16,7,6,4,3,2,1],[16,7,7,3,3,3,1],[16,7,7,4,2,2,1],[17,8,6,4,5,3,1],[17,8,7,4,4,3,1],[17,8,8,4,3,3,1],[16,8,5,4,5,3,1],[16,8,6,3,5,3,1],[16,8,6,4,4,2,1],[16,8,7,3,4,3,1],[16,8,7,4,3,2,1],[16,8,8,3,3,3,1],[16,8,8,4,2,2,1],[17,9,7,4,5,3,1],[17,9,8,4,4,3,1],[17,9,9,4,3,3,1],[16,9,6,4,5,3,1],[16,9,7,3,5,3,1],[16,9,7,4,4,2,1],[16,9,8,3,4,3,1],[16,9,8,4,3,2,1],[16,9,9,3,3,3,1],[17,10,8,4,5,3,1],[17,10,9,4,4,3,1],[17,10,10,4,3,3,1],[16,10,7,4,5,3,1],[16,10,8,3,5,3,1],[16,10,8,4,4,2,1],[16,10,9,3,4,3,1],[17,11,9,4,5,3,1],[17,11,10,4,4,3,1],[17,11,11,4,3,3,1],[16,11,8,4,5,3,1],[16,11,9,3,5,3,1],[17,12,10,4,5,3,1],[17,12,11,4,4,3,1],[17,12,12,4,3,3,1],[17,13,11,4,5,3,1],[17,13,12,4,4,3,1],[16,13,9,4,4,3,1],[17,14,12,4,5,3,1],[16,14,9,4,5,3,1],[16,16,9,4,5,3,1],[17,17,12,4,5,3,1]].map(row=>row.map(BigInt));
const Y=300000, M=512, E=7, W=10n**24n;
const composite=new Uint8Array(Y+1), primes=[];
for(let x=2;x<=Y;x++) if(!composite[x]){
 primes.push(x);
 if(x*x<=Y)for(let j=x*x;j<=Y;j+=x)composite[j]=1;
}
if(primes.length!==25997)throw Error('prime sieve');
const b=BigInt(primes.length-1);
if(11n**10n>=b*4n**10n)throw Error('log lower bound');
const cd=(n,d)=>(n+d-1n)/d;
const lines=[[42n,17n,16n],[39n,14n,16n],[23n,6n,16n],
 [20n,5n,17n],[14n,3n,17n],[6n,1n,17n]];
function run(missingPrime, capped, schedule){
 let V=new Map([[1,W]]), m1=W,m3=W,total=0n; const savings=[];
 for(const pp of primes) if(pp>=7&&pp!==missingPrime){
  const p=BigInt(pp), h=BigInt(schedule(pp)), c=1000n-h;
  const s=p-1n, K=capped[pp]??0, P=K?p**BigInt(K):1n;
  const aZ=K?(P-1n)/s:1n,bZ=K?P:s;
  let keep1=0n,keep3=0n,score=0n;const olds=Array(6).fill(0n);
  for(const [r,w] of V){
   const x=BigInt(r);keep1+=x*w;keep3+=x*x*x*w;
   let top=0n;
   for(const [a,l,u] of lines){const v=u*(1000n*a*x*aZ-l*h*bZ);if(v>top)top=v;}
   score+=w*top;
   if(pp<=41){ for(let j=0;j<6;j++){
    let alt=0n;
    for(const [n,k,...u] of A){const v=(272n/n)*(p*(1000n*(k+u.reduce((A,B)=>A+B,0n))*x*aZ-k*h*bZ)-1000n*(j?u[j-1]:k)*bZ);
      if(v>alt)alt=v;
    }
    olds[j]+=w*alt;
   }}
  }
  if(keep1>m1||keep3>m3)throw Error('moment bounds');
  const first=cd((m1-keep1)*42000n*aZ,17n*c*bZ);
  const third=cd((m3-keep3)*80n*1000000000n*aZ**3n,27n*c*h*h*bZ**3n);
  const base=cd(score,272n*c*bZ);
  total+=base+(first<third?first:third);
  if(pp<=41)savings.push([pp,olds.map(v=>base-cd(v,272n*c*bZ*p))]);
  const L=K||E, B=BigInt(K||E+1), den=c*p**B;
  const w=[(c*p-1000n)*p**(B-1n)];
  for(let e=1;e<=L;e++)w.push(K===e?1000n:1000n*s*p**(B-BigInt(e)-1n));
  const N=new Map();
  for(const [r,v] of V)for(let e=0;e<=L;e++){
   const j=r*(e+1);if(j<=M)N.set(j,(N.get(j)??0n)+v*w[e]);
  }
  V=new Map();
  for(const [j,v] of N)if(v>=den)V.set(j,v/den);
  if(K){let t1=0n,t3=0n; for(let j=1n;j<=BigInt(K);j++){const w=p**(BigInt(K)-j);t1+=w;t3+=(3n*j*j+3n*j+1n)*w;}
  m1=cd(m1*(den+1000n*t1),den);m3=cd(m3*(den+1000n*t3),den);}
  else {m1=cd(m1*(c*s+1000n),c*s);m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);}
 }
 const tail=cd(640n*m3,27n*b*b*100n*8n);

 return [total+tail,savings];
}

const schedule=p=>p<25?280:p<100?330:p<2000?340:400;
const cases=[[{"7":1,"11":1,"13":1,"17":1},"1009431895131559151643704",[[7,0,"938995387195051215135768"],[7,1,"940483482433146453231006"],[7,2,"966773164972828992913545"],[7,3,"973484182713258498048933"],[7,4,"974417889529318255285161"],[7,5,"997760559930812186190856"],[11,0,"971779018324270579649250"],[11,1,"975076317883825041164496"],[11,2,"997211624026484125000050"],[11,3,"984334545585680194000041"],[11,4,"987046067905045650620399"],[13,0,"983690845578554260948182"],[13,1,"985620922229491478334201"],[13,2,"997223227472864259833344"],[13,3,"994181746592331091718476"],[13,4,"995739033008005306956962"],[17,0,"994018403401700052396762"],[17,1,"994579739324613431274371"],[17,2,"999939347447292559407242"],[19,0,"993933874812251321800675"],[19,1,"994715499903813124863702"],[23,0,"999919217092748366512759"]]],[{"7":1,"11":1,"13":1},"1038134934181135573667947",[[7,0,"967698426244627637160011"],[7,1,"969186521482722875255249"],[7,2,"995476204022405414937788"]]]];
for(const [caps,raw,expected] of cases){
 const [base,save]=run(0,caps,schedule);
 if(base.toString()!==raw)throw Error('baseline');
 const lookup=new Map(save);
 for(const [p,j,bound] of expected){const z=base-lookup.get(p)[j];
  if(z.toString()!==bound||z>=W)throw Error('mandatory modulus certificate');
 }
 console.log(expected.map(([p,j])=>p*[1,3,9,5,15,45][j]));
}
```

## Transfer ledger

Anchor: the capped distortion sum and exact low-board hinge. Niche: the [marked deletion conservation audit](../../01-canon/theorems/THM-2370-deletion-martingale-drift-conservation-and-sharp-clone-hostile.md) distinguishes loss at one marked step from the state passed onward. Wildcard: one missing local bonus in the cubic record discussion does not delete the prime or its later carries. Here the deleted modulus changes only one tier at one stage. The next unresolved test is whether the many compulsory early rules can realize near-maximal loss *simultaneously* with the later-stage distortion.
