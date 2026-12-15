# Clean wheel gluing: a gap fiber loses a signed-square shell

The [permanent collar classification](https://github.com/eliottcassidy2000/math/blob/eae43e98a04d699bdbf1f32659aac8c391da9986/research/gilbreath-clean-wheel-prime-collars-symbolic-classification.md) and [gap projection bound](https://github.com/eliottcassidy2000/each-problem/blob/76d6ae391d199582a2c6926b546f4a4024ae07d9/gilbreath/clean-wheel-uniform-collars-growing-gluing-length.md) separate endpoint survival from joint gluing. Even once every gap could occur, a specific gap leaves too few labels. The obstruction is unconditional on cleanliness: it persists when zero labels are freely allowed along the route.

## A hard gap reduces to signed squares of fixed total weight

Use an L-step block with its actual integer weights w_j=c+j centered about zero, where c=−floor((L+1)/2), and put S=Σ|w_j|=floor(L²/4). Compare against the sign word maximizing the integer gap. Flipping the signs on a set of weights costs twice their total absolute weight. Thus the displacement is S−2d, with d=Σ_flips|w_j| between 0 and S.

For p−1≤S≤2p−2, take d=S−p+1. This is the *unique* lift for its gap residue: d−p<0 and d+p=S+1. The terminal label of any route in the fiber is
```
y_max − 2(L+c+1)d + 2T,     T = Σ_flips w_j |w_j|.
```
Here y_max denotes the label of the gap-maximizing word, not a maximizer of the label. The formula follows by substituting L−j+1=(L+c+1)−w_j in the label displacement. For fixed d the signed sum T satisfies |T|≤d² and T≡d mod 2. This alone allows at most d²+1 labels, regardless of how many sign words hit the gap.

## Empty intervals along the shell

For an integer 1≤a≤floor(sqrt(d−1)), when d≥4, split according to whether a flipped absolute weight exceeds d−a.
- If such a weight is signed positively in T, then T≥(d−a+1)²−(a−1)²=d²−2d(a−1), since the sum of all remaining squares is at most the square of their remaining total mass. If it is signed negatively, T≤0.
- Otherwise, every weight is at most d−a. Since d−a≥d/2, the sum of squares is at most (d−a)²+a²: concentrate the mass as far as the individual cap permits. This upper bound holds for T as well.

Thus the open interval between (d−a)²+a² and d²−2d(a−1) is empty. These positive intervals are disjoint, with d−a²−1 missing parity-compatible values in interval a. By reflection the negative intervals are empty too. Write J=floor(sqrt(d−1)). Then the number of possible labels, even before reduction mod p can identify them, is at most
```
U(d) = d²+1 − 2 Σ_(a=1)^J (d−a²−1)
     = d² − (4/3)d^(3/2) + O(d).
```
Use d²+1 for d<4. This bounds distinct labels directly rather than counting all histories.

The collar table leaves at least p−3 backward-viable labels over any fixed phase and gap at p≥11: the forbidden label zero and the reverse first wall take two, then at most one additional label from the other phase rows. For uniform gluing it follows that U(d)≥p−3, so
```
floor(L²/4) ≥ p−1 + sqrt(p) + (2/3)p^(1/4) − O(1).
```
Indeed inverting the upper bound on U gives d≥sqrt(p)+(2/3)p^(1/4)−O(1), and S=p−1+d. Outside the single-lift regime, S<p−1 is already ruled out by the gap bound and S≥2p−1 satisfies the asymptotic requirement automatically. The same asymptotic lower bound applies to a uniform weighted layer with finite costs for every pair of clean endpoints.

At p=101 the gap-only bound is 20, but lengths 20 and 21 both fail even with zero labels allowed. At L=21, from (g,y)=(0,1), the hard gap is 90 and the exact signed-square table has only **59** terminal labels; y=3 is missing and backward viable. At p=401 the gap-only lower bound 40 rises to at least 42; length 41 from the analogous start reaches only **279** labels over gap 380, again missing a viable y=3. For both examples the centered starting phase and terminal phase avoid the exceptional point rows in the collar table.

## Archive transfers

The [named seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/334667a4129076e198ceaa2043a9a281e0f4e5f0/abstract-concepts/finite-transfer-cost-separability-and-seam-matching.md) says to keep the whole seam state; this gives an explicit missing joint seam. The [Project 11 progression ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/25d95f8b15404027f5abe7911f61008cfc8753d1/translations/absolute-shtuka/primitive-rays-versus-marked-packet-progressions.md) uses a congruence plus a small height range to pin an integer lift; here that pins lost gap weight. The [coefficient sign-run proof](https://github.com/eliottcassidy2000/math/blob/e4e767a75d9b201edd42c4eee2410cb07b49ef9b/research/marked-smith-rational-probe-with-known-moments-sharp-rank.md) charges actual observable structure rather than the raw count of candidate sequences. Neither the lower bound nor the replay gives an upper gluing length, a simultaneous CRT path, or consecutive-prime occurrence.

```js
function check(p,L){
 const mod=x=>(x%p+p)%p;
 const c=-Math.floor((L+1)/2), w=Array.from({length:L},(_,j)=>c+j+1);
 const S=w.reduce((s,x)=>s+Math.abs(x),0),d=S-p+1;
 if(d<0||d>=p)throw Error("not single-lift regime");
 let D=Array.from({length:d+1},()=>new Set());D[0].add(0);
 for(const x of w)if(x)for(let j=d;j>=Math.abs(x);j--){
  for(const t of D[j-Math.abs(x)])D[j].add(t+x*Math.abs(x));
 }
 let a=Math.floor(Math.sqrt(d-1)),upper=d*d+1;
 if(d>=4)for(let j=1;j<=a;j++)upper-=2*(d-j*j-1);
 if(D[d].size>upper)throw Error("signed-square envelope");
 const K=w.reduce((s,x,j)=>s+(L-j)*Math.abs(x),1);
 const labels=new Set([...D[d]].map(t=>mod(K-2*(L+c+1)*d+2*t)));
 return {p,L,c,S,d,g:mod(S-2*d),count:labels.size,total:D[d].size,upper,missing:Array.from({length:p},(_,i)=>i).filter(x=>!labels.has(x))};
}
const a=check(101,21), b=check(401,41);
if(a.c!==-11||a.d!==10||a.g!==90)throw Error("phase convention");
if(b.c!==-21||b.d!==20||b.g!==380)throw Error("phase convention");

if(a.count!==59||!a.missing.includes(3)||a.upper!==75)throw Error("101 fixture");
if(b.count!==279||!b.missing.includes(3)||b.upper!==309)throw Error("401 fixture");
```
