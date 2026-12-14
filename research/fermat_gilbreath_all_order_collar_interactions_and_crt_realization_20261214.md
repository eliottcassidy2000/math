# All 262,125 higher interactions of the Gilbreath collar, and a CRT realization theorem

Use the [cap-ten 32-site core and 18 collar ports](https://github.com/eliottcassidy2000/abstract-structures/commit/7217638b556f401aac655cf0c95171780eb895c7). For a port set A of size k≥2, define its pure interaction by the Boolean difference of log singular series at the core:
    log I(A) = Σ_(B⊆A) (−1)^(k−|B|) log S(H∪B).
This is an arithmetic Euler product, not an observed prime frequency. See the [third-order ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/7abb2cf9375862d57017cbc5339d88831effbf71), [fourth-order failures](https://github.com/eliottcassidy2000/math/commit/454ef4a92b7bfce5bffc3dff8ec6d20846db40cd), and [Hardy's all-order local sign](https://github.com/eliottcassidy2000/math/commit/876d1a162c337fc2b8e4419d60c048a07beba395).

## Exact census

The counts by order are:
```
 k    positive   negative   positive with every codim-one face negative
 2          14        139         —
 3          76        740         0
 4         344       2716        11
 5        1226       7342        26
 6        3390      15174        20
 7        7180      24644        33
 8       12961      30797         6
 9       18366      30254         0
10       19673      24085         0
11       16592      15232         0
12       10403       8161         0
13        4818       3750         0
14        1456       1604         0
15         347        469         0
16          53        100         0
17           4         14         0
18           0          1         0
```
There are no ties. Pure interactions become mostly positive at orders 11–13, then negative again. The disappearance of all-negative-face reversals after order eight is particular to this collar, not an all-order sign theorem.

## CRT approximation of finite local patterns

**Theorem.** Fix a positive integer k and a finite set of primes S. At each p in S prescribe residues for labeled distinct integer ports and a nonempty finite labeled core, allowing coincidences of their residues but leaving at least one residue unused by the full union. There are distinct integer offsets realizing those prescriptions whose pure log interactions, simultaneously on all subsets of at least two ports, are arbitrarily close to the sums of the prescribed local log interactions. The core is allowed to move; the assertion is not that one can alter this particular Gilbreath collar’s polarity.

**Proof.** For Y beyond S prescribe all labels equal to zero modulo each other prime p≤Y. Write P=∏_(p≤Y)p. CRT gives representatives in [0,P); add different multiples of P to make all offsets distinct, so their span is at most (number of labels +1)P. At each unprescribed p≤Y the local interaction vanishes (every port lands on an old core residue). For p>Y the union is automatically admissible if Y exceeds the total number of labels.

For any subset, at a remaining prime, a port on an old residue cancels. Otherwise let c≥1 be its number of fresh residue classes, and m=p−ν_p(H). The magnitude of the local log interaction is
    G_c(m)=∫₀^∞ e^(−(m−c)t)(1−e^(−t))^c dt/t.
The sign is positive iff k'−c is odd, where k' is the order of the subset. The integral follows by inserting the integral formula for log and canceling constants in the cth difference. On a prime with no collision among any labels c=k', and G_c(m)≤(c−1)!/(m−c)^c. Thus all distinct-prime tails together are O(Y^(1−k')). For any other prime use (1−e^(−t))^c≤1−e^(−t), giving G_c(m)≤log(1+1/(m−c))≤1/(m−c). Such a prime divides some nonzero label difference. The product of these differences has log size O(log P)=O(Y), by Chebyshev's elementary bound for the product of primes (dyadically, primes in (u,2u] divide binom(2u,u), whose log is O(u)). Hence there are O(Y/log Y) exceptional primes above Y. Their total local weight is O(1/log Y). Constants depend on the number of labels, fixed here, and both errors vanish simultaneously. 

**Fixed-core version.** If an admissible integer core is given in advance, take the other labels congruent to one fixed core label at the unprescribed primes, and require the prescribed partitions to be compatible with its given residues. The same proof works: fixed core elements do not change the O(Y) bound on log span.

**Independent sign programming.** For any fixed nonempty admissible core and k new labels, assign either sign arbitrarily to each of the 2^k−k−1 subsets of order at least two. All signs are simultaneously realizable by integer offsets. Process the subsets in increasing cardinality. At a new prime p dedicated to A, put every label outside A on an old core residue; these labels kill every interaction not contained in A. On A itself use all fresh distinct residues for a negative sign, or one fresh pair collision and all other residues fresh and distinct for a positive sign. No earlier dedicated prime contributes to A, because their active subsets have smaller cardinality or are different sets of equal cardinality. Take p so large that its contributions preserve all already established strict signs on proper subsets. That is possible uniformly over the finite prior list since each new local contribution tends to zero as p grows. This induction prescribes a sign for every subset in a finite prime bank, and CRT approximation with a fixed core preserves every strict sign. This is realization by offsets, not realization as actual prime tuples.

**A direct all-negative-face construction.** In some admissible tuple every immediate face can have negative interaction while the top is positive, at **every** order k≥4. At p=5 put the one core label at 0. If k is even, put all ports in residue 1 (c=1); if k is odd, use residues 1 and 2 with at least two ports in each (c=2). In both cases k−c is odd, and removing a port keeps c fixed, switching the sign. The local magnitudes are nonzero; the approximation theorem preserves this finite set of strict signs globally. Thus the absence of such reversals at orders 9–18 in the Gilbreath collar is empirical structure of its offsets, not a universal constraint. This construction is about offsets, not actual simultaneous primes.

## Certified replay

Expand the positive integral by the convergent log series:
    G_c(m)= Σ_(j≥c) c! S(j,c)/(j m^j),
where S(j,c) is a Stirling number of the second kind. The numerator counts surjections, so it is at most c^j. Bound every retained term by rounding down at scale 10^42. After j terms the omitted scaled tail is at most 10^42 c^(j+1)/[(j+1)m^j(m−c)], so the stopping test leaves at most one further unit. For p>3072 all labels are distinct; summing the derivative bound over integers rather than primes gives negative tail at most (k−2)!/(3072−32−k)^(k−1). These interval operations are integer inequalities; no floating-point sign is used.

```js
const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
const Y=3072,U=1n*10n**42n,ps=[];for(let p=2;p<=Y;p++)if(ps.every(q=>p%q))ps.push(p);
const W=1<<Z.length, wt=new Uint8Array(W);for(let x=1;x<W;x++)wt[x]=wt[x&(x-1)]+1;
const mod=(x,p)=>(x%p+p)%p,L=Array(W).fill(0n),R=Array(W).fill(0n),l=Array(19).fill(0n),r=Array(19).fill(0n);
const C=Array.from({length:19},(_,c)=>{const v=[1n];for(let j=1;j<=c;j++)v.push(v[j-1]*BigInt(c-j+1)/BigInt(j));return v});
const S=Array.from({length:19},()=>[1n]);let last=0;const pw=Array(19).fill(1n);
function extend(k){while(last<k){last++;for(let j=0;j<=18;j++)pw[j]*=BigInt(j);for(let c=0;c<=18;c++){let a=0n;for(let j=0;j<=c;j++)a+=((c-j)&1?-1n:1n)*C[c][j]*pw[j];S[c][last]=a;}}}
const cache=new Map();function bounds(m,c){const key=m*32+c;if(cache.has(key))return cache.get(key);const mb=BigInt(m),cb=BigInt(c);let x=0n,y=0n,mp=mb**BigInt(c-1),cp=cb**BigInt(c-1);for(let k=c;;k++){mp*=mb;cp*=cb;extend(k);x+=U*S[c][k]/(BigInt(k)*mp);y++;if(U*cp*cb <= mp*(mb-cb)*BigInt(k+1))break;}
const v=[x,x+y+1n];cache.set(key,v);return v;}
function add(k,lo,hi){l[k]-=hi;r[k]-=lo;}
for(const p of ps){if(p>318){for(let k=2;k<=18;k++)add(k,...bounds(p-32,k));continue;}
const old=new Set(H.map(x=>mod(x,p))),id=new Map();let allowed=0,res=Array(18).fill(0);for(const [i,z] of Z.entries()){const v=mod(z,p);if(old.has(v))continue;allowed|=1<<i;if(!id.has(v))id.set(v,id.size);res[i]=1<<id.get(v);}
const m=p-old.size, B=Array.from({length:id.size+1},(_,c)=>c?bounds(m,c):[0n,0n]);
if(id.size===18){for(let k=2;k<=18;k++)add(k,...B[k]);continue;}
const a=new Int32Array(W);let q=0;for(let j=1;j<W;j++){q=(q-allowed)&allowed;if(!q)break;const low=q&-q,i=31-Math.clz32(low);a[q]=a[q^low]|res[i];if(wt[q]<2)continue;const c=wt[a[q]],[lo,hi]=B[c];if((wt[q]-c)&1){L[q]+=lo;R[q]+=hi;}else{L[q]-=hi;R[q]-=lo;}}
}
const out=Array.from({length:19},()=>[0,0,0]);const face=Array.from({length:19},()=>[0,0,0,0]);const signs=new Int8Array(W);const f=[1n];for(let i=1;i<=18;i++)f.push(f[i-1]*BigInt(i));const tail=f.map((_,k)=>k>=2?1n+U*f[k-2]/BigInt(Y-32-k)**BigInt(k-1):0n);let nearest=Array(19).fill(null);const bit=x=>Z.filter((_,i)=>(x>>i)&1);
for(let x=1;x<W;x++){const k=wt[x];if(k<2)continue;const lo=L[x]+l[k]-tail[k],hi=R[x]+r[k];if(lo>0n){out[k][0]++;signs[x]=1;}else if(hi<0n){out[k][1]++;signs[x]=-1;}else{out[k][2]++;text(["undecided",bit(x),String(lo),String(hi)]);}const margin=lo>0n?lo:-hi;if(nearest[k]===null||margin<nearest[k][0])nearest[k]=[margin,x];if(k>=3){let pos=0;for(let b=x;b;b&=b-1)if(signs[x^(b&-b)]===1)pos++;if(!pos&&signs[x]===1)face[k][0]++;if(pos===k&&signs[x]===-1)face[k][1]++;if(pos===k&&signs[x]===1)face[k][2]++;if(!pos&&signs[x]===-1)face[k][3]++;}}
console.log(out,face);
```
