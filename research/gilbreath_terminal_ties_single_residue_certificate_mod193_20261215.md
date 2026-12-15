# One residue replaces all strict comparisons in the terminal-tie certificate through 224,743

[Shannon's minimum sign certificate](https://github.com/eliottcassidy2000/math/blob/0d79b35d0f6c7bef3b0eba25203eb476a0bdd737/research/gilbreath_terminal_tie_minimum_sign_certificate_20261215.md) names each first tie and then selects strict comparisons to distinguish the possible terminal gaps. Change the observer: keep the same seed and tie list, and read the new gap modulo one fixed integer. Through the actual prefix ending at 224,743, modulus **193** suffices for every endpoint; every modulus from 2 through 192 fails at some endpoint. This eliminates the need for any extra strict comparisons, not necessarily the need for as many bits. It does not eliminate the named ties.

## Exact observer and a built-in lattice

With the earlier labels fixed, the terminal gap x≥1 evolves by the named absolute differences x_(j+1)=|x_j−A_j|. The reported tie is x_t=0. Reverse it by x_j=A_j±x_(j+1), enforcing the exact reachable lower bound ℓ₀=1 and ℓ_(j+1)=max(0,ℓ_j−A_j), and deduplicate. Every resulting integer endpoint is viable; no primality or parity requirement on the alternative labels is imposed. For the real gap g and alternative difference set Δ={|x−g|: x≠g}, an input modulus m distinguishes g **iff no element of Δ is divisible by m**. Thus one replay with a divisor sieve gives both success and a counterexample for every failed modulus.

In fact let d=gcd(A₀,…,A_(t−1)). Every viable endpoint x has x≡Σ_j A_j mod 2d if d>0: invert from zero; each current value is a multiple of d, so its two signs are indistinguishable mod 2d. All these actual rays have d even, and all alternatives differ from the true gap by a multiple of four. This explains why mod 3, 6 and 12 perform identically here: for an existing multiple of four their divisibility tests are the same. In the degenerate all-zero-driver case a positive initial gap cannot reach the tie. This built-in lattice is not a statement that every allowed multiple appears.

## Reproducible finite result

The same three seed signs and prime-multiple condition recover the seed 2,3,5,7,11. On the remaining 19,996 named right edges, the replay produces 120,229 distinct nonactual candidates counted per endpoint, maximum difference 1,320. Inducting through the known tie list, the single same modulus 193 resolves every edge from its gap residue and the already reconstructed prefix. It suffices to read residues at the 18,283 edges where the inverse list is not a singleton; the 1,713 others need only the tie. The following comparison uses the **same** candidate bank, not separate tests for different arithmetic classes.

| Modulus | Endpoints uniquely recovered | Surviving alternatives across all endpoints |
|---|---:|---:|
| 3, 6 or 12 | 7,890 | 32,312 |
| 15 or 30 | 18,008 | 2,511 |
| 193 | 19,996 | 0 |
| 210 | 19,980 | 16 |
| 512 | 19,992 | 4 |
| 1,024 | 19,996 | 0 |

In particular success is not monotone in m. At 3499 the actual gap 8 has an alternative at distance 192, so modulus 192 fails there. The least successful fixed power of two is 1,024: a distance of 512 occurs at 25,541, 172,969, 188,137, and 196,271. Modulus 193 is optimal only as a *single fixed input residue modulus* for this exact seed, finite prime prefix and tie schedule; this is not a minimum-bit claim. A general loose upper bound is m>Σ_j A_j, since every inverse endpoint is in [1,Σ_j A_j]. Neither a growing-prime bound on that sum nor eventual occurrence of a tie follows. Compare [Ramanujan's sign-free full residue diagonal](https://github.com/eliottcassidy2000/math/blob/4d3395b63d70791c9ffc10fd0e2638c7bab3b788/research/ramanujan_gilbreath_signfree_terminal_single_progression_20261215.md), which targets the apex with many residue reads and no supplied tie, rather than the entire next label.

```js
const N=20000,max=230000,S=new Uint8Array(max+1),P=[];
for(let p=2;p<=max&&P.length<=N;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=max;j+=p)S[j]=1}
const A=new Int32Array(N+1), mods=[2,3,5,6,7,8,10,12,15,16,24,30,32,64,128,210,256,512,1024], stat=mods.map(()=>[0,0,0]), hist={}, best={};
let ties=0, alt=0,worst=0,worstPrime=[], noTie=[];
const bad=new Map();let maxDiff=0, minDg=Infinity;const gcd=(a,b)=>b?gcd(b,a%b):a;
const v2=d=>{let v=0;while(d%2===0){v++;d/=2;}return v;};
for(let n=0;n<=N;n++){
 let x=P[n],prev=A[0],first=0;A[0]=x;const ds=[];
 for(let r=1;r<=n;r++){
  if(r>=2&&!first)ds.push(prev);
  const old=A[r];x=Math.abs(x-prev);A[r]=x;prev=old;
  if(x===0&&!first)first=r;
 }
 if(n<5)continue;
 if(!first){noTie.push(P[n]);continue;}
 const gap=P[n]-P[n-1],ell=[1];
 for(const d of ds)ell.push(Math.max(0,ell.at(-1)-d));
 let vals=new Set([0]);
 for(let j=ds.length-1;j>=0;j--){const next=new Set();for(const u of vals){if(ds[j]+u>=ell[j])next.add(ds[j]+u);if(ds[j]-u>=ell[j])next.add(ds[j]-u);}vals=next;}
 if(!vals.delete(gap))throw Error("missed endpoint");
 ties++;alt+=vals.size;
 const dist=[...vals].map(y=>Math.abs(gap-y));
 const g=ds.reduce(gcd,0);
for(const d of dist){if(g===0||d%(2*g))throw Error("common lattice");maxDiff=Math.max(maxDiff,d);
for(let b=1;b*b<=d;b++)if(d%b===0){if(!bad.has(b))bad.set(b,[P[n],gap,d]);if(!bad.has(d/b))bad.set(d/b,[P[n],gap,d]);}}
if(g)minDg=Math.min(minDg,g);
 const k=dist.length?Math.max(...dist.map(v2))+1:0;
 hist[k]=(hist[k]||0)+1;
 if(k>worst){worst=k;worstPrime=[];}if(k===worst)worstPrime.push([P[n],gap,dist]);
 let minimal=1;while(dist.some(d=>d%minimal===0))minimal++;
 best[minimal]=(best[minimal]||0)+1;
 for(let i=0;i<mods.length;i++){
  const rem=dist.filter(d=>d%mods[i]===0).length;
  if(!rem)stat[i][0]++; stat[i][1]+=rem; stat[i][2]=Math.max(stat[i][2],rem);
 }
}
if(P[N]!==224743||ties!==19996||hist[0]!==1713)throw Error("census");
const first=(start,step)=>{while(bad.has(start))start+=step;return start;};
const firstPrime=(()=>{for(let p=2;;p++){if(!bad.has(p)&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))return p;}})();
if(first(2,1)!==193||bad.has(193)||hist[10]!==4||maxDiff!==1320)throw Error("fixed modulus census");
console.log({ties,alt,hist,worst,worstPrime:worstPrime.map(p=>p[0]),stat:mods.map((m,i)=>[m,...stat[i]]),best,noTie,maxDiff,minDg,fixed:first(2,1),oddFixed:first(3,2),primeFixed:firstPrime,neighbor:bad.get(first(2,1)-1),dyadicFailure:bad.get(512)});

```

## Exact binary refinement: eight fixed gap bits, and each is necessary

In the same protocol, if the auxiliary read must be a fixed subset of the gap's ordinary binary positions, the unique minimum is to read bits 2 through 9 (bit 0 is the units bit). Bits 0 and 1 already follow from the common residue mod four. The read is sufficient by the modulus-1,024 result above. It is necessary bit by bit: the following viable pairs have XOR exactly the single bit in the first column. No observation of any other bit can separate such a pair.

| Bit index | Terminal prime | Real gap | Viable alternate gap |
|---:|---:|---:|---:|
| 2 | 13 | 2 | 6 |
| 3 | 31 | 2 | 10 |
| 4 | 137 | 6 | 22 |
| 5 | 337 | 6 | 38 |
| 6 | 1153 | 2 | 66 |
| 7 | 3499 | 8 | 136 |
| 8 | 7297 | 14 | 270 |
| 9 | 25541 | 4 | 516 |

Replay check: after deleting the real gap from each inverse set, record the first tuple `(P[n], gap, x)` for each `gap ^ x`. The 255 distinct nonzero XOR masks contain all eight one-bit masks above. This proves optimality for **fixed raw-gap bit positions** only, not for adaptive reads, arbitrary encoders, or bits used to convey the tie addresses. The gap quotient obtained by subtracting its forced residue mod four and dividing by four also has least successful fixed ordinary modulus 193: replace the divisor test on a difference d with that on d/4. This different normalization does not improve the fixed modulus in this corpus.
