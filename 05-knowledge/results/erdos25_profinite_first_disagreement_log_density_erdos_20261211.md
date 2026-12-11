# Erdős #25: profinite shifts with summable first-disagreement cost

**PROVED, restricted.** A common profinite shift can disagree with every rational translate, even at every prime, and still give the logarithmic density in [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). The relevant cost is the reciprocal size of the prime power at which the shift first disagrees with a rational background. This permits arbitrary modulus families with unbounded common factors. It does not solve the unrestricted problem.

## The theorem

Fix \(\beta=(\beta_p)_p\in\widehat{\mathbb Z}=\prod_p\mathbb Z_p\). Take arbitrary moduli \(m_i\), with row \(i\) in the class \(\beta\bmod m_i\) and any finite activation threshold \(T_i\ge m_i\). Let \(C\in\mathbb Z,\ v\in\mathbb N\), and for \(p\nmid v\) put \(\nu_p=v_p(v\beta_p-C)\), allowing \(+\infty\). Assume
\[
 \sum_{\substack{p\nmid v\\ \nu_p<\infty}}\frac1{p^{\nu_p+1}}<\infty .
 \tag{1}
\]
Then the activated union is approximable by finite original prefixes in upper logarithmic density. Its logarithmic density equals the Haar measure of the unactivated union. A finite union of such families also has this property, with separate backgrounds, shifts and threshold choices.

In particular, if \(\beta_p\equiv0\bmod p\) for every prime, the conclusion holds for all moduli even if no \(\beta_p\) is zero. More generally it is enough for \(\beta_p\equiv C/v\bmod p\) off a set of primes with summable reciprocals, ignoring the finitely many primes dividing \(v\). In this application no equidistribution or independence estimate is used: the only background theorem is [Davenport–Erdős on sets of multiples](https://www.renyi.hu/~p_erdos/1936-04.pdf). The finite rational-translate case (and the coprimality repair) is already recorded in [Structured residues](https://erdosproblems.ai/wiki/research/erdos_25/structured_residues); the new step here is the infinite first-disagreement cut.

## Proof

Choose a finite prime set \(S\) containing the divisors of \(v\) so that the sum in (1) outside \(S\) is below \(\epsilon\). Omit any row having, for some \(p\notin S\) of finite \(\nu_p\), a modulus exponent at least \(\nu_p+1\). All such rows for the given \(p\) hit in the same carrier \(\beta_p\bmod p^{\nu_p+1}\), and the modulus of that carrier divides each arriving modulus. Their total number of hits up to \(X\), even while counting simultaneously over all such \(p\), is at most \(\epsilon X\): the delayed carrier count is at most \(X/p^{\nu_p+1}\). The omitted Haar mass is bounded by the same sum.

Within \(S\), choose finite depth bounds \(k_p\) with \(\sum_{p\in S}p^{-k_p-1}<\epsilon\), and omit an exponent exceeding \(k_p\) via the single carrier \(\beta_p\bmod p^{k_p+1}\). This costs another \(\epsilon X\) hits and at most \(\epsilon\) Haar mass. In particular the omitted upper logarithmic density is at most \(2\epsilon\) by summation by parts.

Each retained row has \(m_i=d_iq_i\), where \(d_i\) is the full \(S\)-part. There are finitely many \(d_i\), and the congruence on each such group is exactly
\[
   n\equiv\beta\bmod d_i,\qquad q_i\mid vn-C .
\]
Indeed \(p\nmid v\) on the cofactor and its exponent is at most \(\nu_p\) whenever the latter is finite. No claim of independence among the \(q_i\) is needed.

For a fixed \(d\), let \(Q\) be its cofactor set and \(Q_0\) a finite increasing exhausting subset with one original witness per cofactor. Beyond the finite maximum activation time of those witnesses and the finite region \(vn-C\le0\), any additional hit in the group maps under \(t=vn-C\) into \(M(Q)\setminus M(Q_0)\), where \(M\) denotes the union of positive multiples. The normalized harmonic count of the inverse image of a set of positive \(t\)'s is at most \(v\) times its upper logarithmic density, because
\[
 1/n=v/(t+C)=v/t+O_{v,C}(t^{-2})
\]
and one can bound the sum over the one affine progression by the unrestricted positive sum. By Davenport–Erdős \(\operatorname{ld}(M(Q))\) is the limit of the finite union densities, so this upper error tends to zero. Intersecting with the fixed \(d\)-cell only decreases the error. Combining the finitely many cells and letting \(\epsilon\) tend to zero proves finite-prefix approximation. Each finite activated prefix eventually agrees with a periodic set, so the limit of its densities is the unactivated Haar width. The same union-bound argument proves the finite-family claim.

## Logarithmic but not natural: a genuinely nonrational example

Take \(\beta_p=p\) for every prime, and \(C=0,\ v=1\). Include all sufficiently large prime-square moduli \(p^2\); the residue for each is \(p\). They cannot be covered by finitely many rational congruence patterns \(v_j a_i\equiv C_j\bmod m_i\), even without a coprimality proviso. A single pattern working on infinitely many of these primes would give \(p\mid C_j\) for infinitely many \(p\), hence \(C_j=0\), and then \(p\mid v_j\) for infinitely many \(p\), impossible. The total prime-square Haar cost can be made less than \(1/40\) by starting late enough.

Additionally, in each of a sequence of disjoint intervals \((N_j,2N_j]\) include all squarefree moduli. Every such modulus has residue zero for this very same profinite shift. Choose \(N_j\) increasing fast enough that the density of the multiples of *all* moduli in \((N_j,2N_j]\) is below \(2^{-j}/40\) for \(j\ge1\). That choice is possible by the classical divisor-interval estimate discussed in [Ford, §1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf). Thus the entire Haar width, and by the theorem the logarithmic density of the hits, is at most \(1/20\). The moduli are distinct since prime squares are not squarefree.

With ordinary activation \(T_m=m\), each selected squarefree \(m\in(N_j,2N_j]\) contributes the distinct hit \(2m\le4N_j\). The squarefree count on that interval is \((6/\pi^2+o(1))N_j\), by the elementary Möbius-square inclusion–exclusion. Hence the upper natural density of the activated union is at least \(3/(2\pi^2)>1/20\). If natural density existed it would equal logarithmic density by partial summation. This gives a log-only separation outside every finite rational pattern catalogue; it is a variant of the classical Besicovitch obstruction, not a negative answer to #25.

## Boundary and finite replay

If the first-disagreement budget diverges (e.g. first-digit disagreement at all primes), the carrier truncation no longer proves anything; that does not imply lack of density. The useful unresolved question is whether one can replace (1) with a criterion that charges a disagreement only when its original row is not yet covered. The replay checks both zero and nonunit rational backgrounds, legal first-disagreement carriers, delayed prefix bounds, and the retained cell identity.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){for(let b=0;b<m;b++)if(mod(a*b,m)===1)return b;throw Error("inverse");}
function pp(m){const x=[];for(let p=2;p<=m;p++)if(m%p===0){let z=1,e=0;do{m/=p;z*=p;e++;}while(m%p===0);x.push([p,e,z]);}return x;}
let checked=0,omitted=0,witnesses=0,prefixes=0;
for(const [v,C,keep,depth] of [[1,0,[2,3,5],p=>1],[6,-5,[2,3,7],p=>p%3]]){
 const cell=(p,z)=>v%p===0 ? mod(2*p+1,z):mod(C*inv(v,z)+p**depth(p),z);
 const total=new Uint8Array(2401),ret=new Uint8Array(2401),G=new Map();
 for(let m=2;m<=1200;m++){
  let d=1,q=1,a=0,s=1,c;
  for(const [p,e,z] of pp(m)){
   const b=cell(p,z);
   a+=s*mod((b-a)*inv(s,z),z);s*=z;
   if(keep.includes(p)){
    d*=z;
    if(e>3)c= [p**4,cell(p,p**4)];
   }else{
    q*=z;
    if(e>depth(p))c=[p**(depth(p)+1),cell(p,p**(depth(p)+1))];
   }
  }
  if(d*q!==m||gcd(d,q)!==1)throw Error("decomposition");
  if(c){
   const [r,b]=c;
   if(m%r||a%r!==b)throw Error("illegal carrier");
   G.set(c.join(","),c);omitted++;
  }else{
   if(gcd(v,q)!==1||mod(v*a-C,q)!==0)throw Error("rational background");
   for(let n=1;n<=48;n++){
    if((n%m===a)!==(n%d===a%d&&mod(v*n-C,q)===0))throw Error("cell equivalence");
    witnesses++;
   }
  }
  const T=m+((m%7)*m);
  for(let n=T+mod(a-T,m);n<total.length;n+=m){total[n]=1;if(!c)ret[n]=1;}
  checked++;
 }
 let a=0;
 for(let X=1;X<total.length;X++){
  a+=total[X]-ret[X];
  const bound=[...G.values()].reduce((s,[r])=>s+Math.floor(X/r),0);
  if(a>bound)throw Error("tail count");
  prefixes++;
 }
}
console.log({checked,omitted,witnesses,prefixes});
```

Output: `checked=2398, omitted=249, witnesses=103152, prefixes=4800`.
