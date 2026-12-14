# The last-reflection certificate: disjoint supports and logarithmically many reads

[The suffix-budget radius](https://github.com/eliottcassidy2000/math/blob/a4908fdaa3a70ea905474865d663562e81a4ce16/research/gilbreath_exact_suffix_budget_full_height_one_basin_20261214.md) bounds an entire interval of trial gaps. The same budget identifies exactly which *individual prefix heights* must be read to decide an individual trial gap, even where the entire interval does not pass. Unlike [the Pascal first-address decoder](https://github.com/eliottcassidy2000/math/blob/bbd20818291f35bcfabd321ba7aa3a11602aeb5f/research/gilbreath_pascal_transport_profiles_first_occurrence_decoder_20261214.md), these are addresses of actual integer folds, before taking a residue quotient.

Let a_0,...,a_(m−1) be nonnegative integral drivers. Set u_0=z≥0, u_(i+1)=|u_i−a_i|, S=∑a_i, and e_i=a_i−∑_(j>i)a_j. Write t_+=max(t,0). For every H≥0,

    (u_m−H)_+ = (z−S−H)_+ + ∑_i(e_i−u_i−H)_+ .

**At most one term on the right is positive.** An increasing-or-tied trajectory gives the first term. Suppose instead that e_i−u_i>H. Then a_i>u_i; its reflected output is a_i−u_i, greater than the sum of all later drivers. Every later fold is therefore strictly increasing; i must be the unique last strict reflection. Conversely when there is a last strict reflection, the exact final height is e_i−u_i, since all remaining edges subtract their drivers. The ray positive term is possible only if z>S, when no strict reflection happens. These are exact equalities for integer or real inputs. In particular the failure sets are literally disjoint, without a nonoverlapping-tiling ansatz.

## Height-one prime certificate

For a prime prefix with old wall 1, use its even drivers and set H=2; the last odd driver gives height |u_m−1|. Every even gap z≤S+2 therefore passes iff every **hot** index e_i≥4 satisfies u_i≥e_i−2. At a hot index the only extra information required is u_i truncated above at e_i−2. The mod-four read fixes u_i≡z−∑_(j<i)a_j (mod 4), independent of signs. More generally if an exact mod-M chart is already stored, its least nonnegative u_i residue can rule out a hot index when it meets this lower bound.

If the largest e_i is 4, only a zero at a hot index can cause failure. All such zeros lie on the *same* input rail z≡S (mod 4): e_i=4 implies a_i+∑_(j>i)a_j≡0 (mod 4). Thus the other mod-four rail is safe throughout the cap. On the dangerous rail the bad sets are disjoint. The labels/bits alone do not certify their integer zero tests. For a=(6,2,0), the hot site's forbidden value 0 produces output u_m=4; the trial gaps z=0 and z=4 are on the same rail but give u_m=4 and u_m=0.

If there are k hot indices and the largest driver is M, then M≥4·2^(k−1) when k≥1: scan from right to left, and each hot index contributes at least the accumulated suffix plus 4, more than doubling that suffix. Equivalently there are at most 1+floor(log₂(M/4)) hot sites for M≥4, and none otherwise. The power-of-two board a=(4·2^(k−1),...,8,4) has exactly k hot sites and all e_i=4. For each hot i the trial z=∑_(j<i)a_j reaches zero at i and then fails; all k witnesses are distinct by the last-reflection identity. Thus the logarithmic count is sharp for the class of even fold lists, not a claim about sharpness for prime-driven lists.

## Relation to actual primes and other tracks

On the existing consecutive-prime audit through depth 8192 the hot set was empty; no failure on that tape is claimed. [Excellent local word statistics alone](https://github.com/eliottcassidy2000/math/blob/4f2cdfa9299ce8d22d370ca4c7d646ec3e521556/research/gilbreath_normal_residue_tapes_arbitrarily_slow_dyadic_radius_20261214.md) do not guarantee a big S. These facts separate two different targets for real primes: rule out the all-increasing escape z>S+2, and handle a nonempty hot list if one occurs. The new formula allows the latter without blanket suffix dominance or recovering every comparison.

Three archive routes: [tropical odd-cycle independence](https://github.com/eliottcassidy2000/math/blob/e655fb8612b896acf7a333bf1c63ceefe7d15697/04-computation/tropical_cluster_H.py) suggested replacing a gate tree by an upper envelope; here the positive supports are even disjoint. [The lonely-runner deck as a Smith diagram](https://github.com/eliottcassidy2000/math/blob/b93cd3ddd4d6ee0df77c1379064ff563ae1373c3/07-reflections/the-deck-is-a-smith-diagram-opus-S300.md) suggested calculating the remaining capacity on the far side of a switch rather than using its residue. [The ordered-partition formula for Hamilton path moments](https://github.com/eliottcassidy2000/math/blob/38b465337b9b8c338e918c6d250599d6152c5275/04-computation/sigma_general_formula.py) suggested labeling contributions by a unique combinatorial witness, here the last strict reflection. The tournament transfer is a certification design for a disjoint branch sum, not a new Chan–Pak construction. The mixed integral/residue register is a comparison test, not an absolute shtuka.

Replay: 296,875 driver/input pairs, with thresholds 0,2,4,6 checked on each pair.

```js
for(let key=0;key<15625;key++){
  let a=[],v=key;for(let i=0;i<6;i++){a.push(2*(v%5));v=Math.floor(v/5)}
  let S=a.reduce((x,y)=>x+y,0),tail=S,es=[];
  for(const x of a){tail-=x;es.push(x-tail)}
  for(let z=0;z<=S+12;z+=2){
    let x=z,vs=[z-S];for(let i=0;i<a.length;i++){vs.push(es[i]-x);x=Math.abs(x-a[i])}
    let pos=vs.filter(v=>v>0);
    if(pos.length>1||x!==(pos[0]??0))throw Error("disjoint");
    for(let H of [0,2,4,6])if((x>H)!==vs.some(v=>v>H))throw Error("threshold");
  }
}
```

## Extended consecutive-prime audit

Independently streamed the actual prime tape through 32,768 updates (last prime 386119). The largest suffix deficit was 2; the hot list was empty at every prefix and every actual next gap landed in the unit-height basin. Between updates 8193 and 32768, the smallest margin S+2−g was 8028, at update 8259 after prime 84761, with S=8052 and g=26. This extends the earlier finite replay and says nothing by itself about the infinite cap.

```js
const N=32768,s=new Uint8Array(410000),p=[];
for(let j=2;j<s.length&&p.length<N+2;j++)if(!s[j]){
  p.push(j);for(let t=j*j;t<s.length;t+=j)s[t]=1;
}
let A=new Uint32Array(N+3),B=new Uint32Array(N+3);A[0]=1;
let maxE=0,minSlack=Infinity,minAt;
for(let n=1;n<=N;n++){
  let S=0,E=0;
  for(let i=n-2;i>=0;--i){E=Math.max(E,A[i]-S);S+=A[i];}
  maxE=Math.max(E,maxE);
  const g=p[n+1]-p[n];
  if(n>8192&&S+2-g<minSlack){minSlack=S+2-g;minAt=[n,p[n],g,S];}
  B[0]=g;for(let i=0;i<n;i++)B[i+1]=Math.abs(B[i]-A[i]);
  if(A[n-1]!==1||B[n]!==1||E>2||g>S+2)throw Error(n);
  [A,B]=[B,A];
}
if(p.at(-1)!==386119||maxE!==2||minSlack!==8028||minAt.join()!=="8259,84761,26,8052")
  throw Error("prime census");
```
