# Shared Catalan widths: exact mass defect by imbalanced signed cuts

**Summary.** In the central thick-fibre model for [Erdős #600](https://www.erdosproblems.com/600), drop the assumption of two preset widths. Prescribe only the large total shore mass, and let the individual widths vary over multiples of the Catalan factor. The minimum number of non-tight charts has an exact deletion formula for *every* odd modulus. At prime-power modulus it reduces to one imbalanced signed cut. This is a host-wide certificate within the marked chart model, not a proof about unrestricted extremizers.

Start with the [Catalan period lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) and [shared-width bisection model](https://github.com/eliottcassidy2000/math/commit/c35c3442513f629b848578fd4dc0747d0bc742e5). The inspiration from the [one-prime budget for midpoint reflections](https://github.com/eliottcassidy2000/math/commit/4145fb7c3f666e09e88db100d8f2805cef89ba11) is to keep the two color classes separately marked: a matching may satisfy every local pair constraint while a global parity or mass rules it out.

## Set-up and exact deletion formula

In the one-page host choose centers and shores so each old triangle has one center, with fiber size 2k at every center, k≥2, and cap K≥2 in each inflated chart. Write C=Cat(k), p=2k+1. The shore graph H has one edge per chart; chart edge scores add by the unique-parent-triangle property. The widths w_v are divisible by C, deep in the central chamber and otherwise free except for their sum. Write r_v=w_v/C mod p, and prescribe a residue M for the normalized total. Tightness at edge uv is exactly r_u+r_v=0 mod p. Call the other edges defective. Unlike the two-width bisection model, zero and every other residue are allowed, and there is no prescribed sign histogram.

For a deleted edge set F, let H_F=H\F. In each bipartite component J, including a singleton, pick a bipartition and write Δ_J=|A_J|−|B_J|. Put
```text
d(F) = gcd(p, Δ_J for bipartite components J of H_F).
```
The exact minimum defective count at total residue M is
```text
min { |F| : d(F) divides M }.
```
Indeed tightness propagates the chosen residue with a minus sign along every edge of a retained component. On an odd cycle this gives r=−r and hence r=0 because p is odd. A bipartite component instead contributes precisely Δ_J r_J to the total, each r_J freely chosen. The generated subgroup of Z/p is exactly the multiples of d(F). Every labelling deletes at most its own defective edges to meet this test; any F meeting the test gives a labelling with no defective edges outside F, which proves equality.

**Exact lifting to physical widths.** Given sufficiently large normalized total T≡M mod p, choose representatives 0≤r_v<p. Set q=(T−Σ r_v)/p, an integer. Distribute q among the vertices with integers q_v differing by at most one and set w_v=C(p q_v+r_v). They have the prescribed sum and desired residues, and differ pairwise by at most C(2p−1). As T grows they are arbitrarily deep and nearly balanced, hence satisfy the central promise at every chart. Choose a local optimum at each chart independently once widths are fixed. Thus this is an exact count of charts that must fall short, not just feasibility of projected residues. If individual width lists rather than just total mass are prescribed, this lifting step is not valid in general.

## One signed region suffices at a prime power

For disjoint sets A,B (at least one nonempty) put U=A∪B and
```text
D(A,B) = e_H(A) + e_H(B) + e_H(U,V\U).
```
When p is an odd prime power and M≠0, the exact answer becomes
```text
min { D(A,B) : gcd(p, |A|−|B|) divides M }.
```
For the upper bound solve (|A|−|B|)r=M mod p, assign phases +r to A, −r to B and 0 outside U. Since r≠0 and p is odd, exactly the counted edges are defective. For the reverse direction apply the deletion formula to the actual defective edges of an optimal assignment. The divisors gcd(p,Δ_J) form a chain under divisibility, so some one bipartite component J already has gcd(p,Δ_J)|M. Take its two parts: every edge internal to one part and every edge leaving J was deleted, so D is at most the optimum. The zero case has the all-zero labelling with no defects.

Two consequences:

- If H is d-regular and d-edge-connected, any proper region pays at least d, while a singleton always pays exactly d. In this case the answer is the smaller of d and the smallest number of uncut edges of a whole-graph bipartition with gcd(p,|A|−|B|)|M. This is *not* balanced bisection unless another condition enforces a balance.
- The triangle-free Petersen shore host has d=3, edge connectivity 3, and maximum cut 12 of its 15 edges (the replay checks every shore cut). Thus for any p an odd prime power and any nonzero normalized mass residue the exact number of defective charts is **three**: proper regions cost at least three, every whole cut leaves at least three, and a singleton attains three. Attach a private center to each shore edge to realize this as a one-page parent host. By contrast on C₅ an alternating 3|2 full cut has one defect with imbalance one, so the corresponding minimum is one, not the singleton cost two. Both tests allow all width phases before optimization.

## Composite moduli can need several regions

For a general odd p one can always take at most ω(p) nonzero retained components in an optimal deletion solution. To see this, choose at most one witness component for each prime-power divisor of p at which the valuation of M is not already saturated. Its gcd valuation must be at most that of M. The gcd over this selected family still divides M, so choose residues on those components and put phase 0 on the rest. This preserves tightness on all edges retained before the thinning and cannot increase the optimum.

This bound cannot be reduced uniformly. At p=15, take two separate shore stars of imbalances 3 and 5, namely K_(1,4) and K_(1,6). A normalized total of residue 1 is tight with both components, from 3·2+5·2=16≡1; neither component can supply it alone. More generally, for each distinct prime-power divisor q_i of p use a bipartite component with imbalance p/q_i (a suitable star). To reach unit mass residue without deleting an edge, each must be used. The need for more than one *phase region* comes from the composite mass group, not from the local capacity formula.

## Consequence for actual scores, and the limit of the method

In the central chamber the local upper line is γ(w_u+w_v), with γ=(K+2)k(k+1)/p. All actual chart scores are integers. A defective chart therefore loses at least 1/q₀, where q₀ is the reduced denominator of γC (including q₀=1). Multiplying the exact defective count by 1/q₀ gives an unconditional total loss from the sum of those independent chart lines for these marked hosts. In a regular host the relaxed sum itself is fixed by the total mass, so this is a strict bound on the achievable total. The estimate is a lower bound on total rounding loss, not an exact minimization of its value when different defective residues have different prices. It also does not force a near-extremal one-page graph to admit this particular marking or ensure an unrestricted cap-two gain.

## Spectral robustness for additional phase constraints

Suppose a later host construction forces m vertices to have nonzero phase, or forces phases in many antipodal pairs. Use basis vectors e_r and the orthogonal involution J e_r=e_(−r). A defective edge contributes exactly 2 to the squared-distance sum Σ_uv ||e_(r_u)−J e_(r_v)||². Split each e_(r_v) into its J-even part x_v and J-odd part y_v. If L=D−A and Q=D+A are the shore Laplacian and signless Laplacian, respectively, then
```text
2·#defects = <x,Lx> + <y,Qy>.
```
The odd term has norm mass m/2, since a nonzero phase and its negative are distinct and zero has no odd part. For connected H, let n₀ be the number of zero phases and n_j the totals in each nonzero antipodal pair. The even variance is exactly n₀+m/2−n₀²/n−Σ_j n_j²/(2n). Consequently
```text
#defects >= λ_min(Q)·m/4
            + (λ₂(L)/2)·[n₀+m/2−n₀²/n−Σ_j n_j²/(2n)] .
```
This sees not only the usual signless-Laplacian frustration inside one nonzero residue pair, but also the Laplacian price of using different antipodal pairs. The even-sector mixing term is unchanged by sign flips within any antipodal pair. This optional estimate complements the exact mass-only formula; that formula can often choose a sparse phase support instead.

## Replay

737 small graph/modulus checks compare labelled solutions to the edge-deletion formula, and prime-power cases to the signed-region formula. The Petersen check is independent of chart enumeration.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function bestLabel(n,E,p){const B=Array(p).fill(Infinity),r=Array(n).fill(0);function scan(i,s){if(i===n){const t=E.reduce((z,[a,b])=>z+Number((r[a]+r[b])%p!==0),0);B[s]=Math.min(B[s],t);return;}for(let a=0;a<p;a++){r[i]=a;scan(i+1,(s+a)%p);}}scan(0,0);return B;}
function deleted(n,E,p){const B=Array(p).fill(Infinity);for(let mask=0;mask<1<<E.length;mask++){const Q=Array.from({length:n},()=>[]);let c=0;for(const [i,[u,v]] of E.entries())if(mask>>i&1)c++;else{Q[u].push(v);Q[v].push(u);}
 const a=Array(n).fill(-1);let d=p;for(let i=0;i<n;i++)if(a[i]===-1){const S=[i];a[i]=0;let bad=false,delta=0;for(let j=0;j<S.length;j++){const v=S[j];delta+=a[v]===0?1:-1;for(const x of Q[v])if(a[x]===-1){a[x]=1-a[v];S.push(x);}else if(a[x]===a[v])bad=true;}if(!bad)d=gcd(d,Math.abs(delta));}
 for(let s=0;s<p;s+=d)B[s]=Math.min(B[s],c);}
 return B;}
function region(n,E,p){const B=Array(p).fill(Infinity),r=Array(n).fill(0);B[0]=0;function scan(i,delta){if(i===n){if(r.every(x=>x===0))return;const d=gcd(p,Math.abs(delta));const nbad=E.reduce((z,[a,b])=>z+Number(r[a]+r[b]!==0),0);for(let s=d;s<p;s+=d)B[s]=Math.min(B[s],nbad);return;}for(const a of [-1,0,1]){r[i]=a;scan(i+1,delta+a);}}scan(0,0);return B;}
const atlasH=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[5+i,5+(i+2)%5],[i,5+i]]).flat();
function statsPetersen(){let maxcut=0,imb=[];let minProper=Infinity;
 for(let m=0;m<1024;m++){const z=atlasH.filter(([x,y])=>(m>>x&1)!==(m>>y&1)).length;const b=m.toString(2).replaceAll("0","").length;if(z===maxcut)imb.push(b);if(z>maxcut){maxcut=z;imb=[b];}if(m>0&&m<1023) minProper=Math.min(minProper,z);}
 const best=region(10,atlasH,5);
 if(maxcut!==12||minProper!==3||best.join(",")!=="0,3,3,3,3")throw Error("Petersen");
 return {maxcut,minProper,best};}
const ck=(a,b)=>String(a)===String(b);let total=0;
for(let n=2;n<=5;n++){const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let mask=0;mask<1<<E.length;mask++){if(n===5&&mask%7)continue;const F=E.filter((_,i)=>mask>>i&1);
 for(const p of n<=4?[3,5,9,15]:[3,5,9]){const a=bestLabel(n,F,p),b=deleted(n,F,p);if(!ck(a,b))throw Error([n,p,mask]);if(p!==15&&!ck(a,region(n,F,p)))throw Error("prime power");total++;}
 }}
const cyc=Array.from({length:5},(_,i)=>[i,(i+1)%5]);
if(region(5,cyc,9).join(",")!=="0,1,1,1,1,1,1,1,1")throw Error("C5");
console.log({total,petersen:statsPetersen()})
```
