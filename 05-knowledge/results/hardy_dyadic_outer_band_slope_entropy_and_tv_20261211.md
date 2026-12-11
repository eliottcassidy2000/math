# The near-Fermat slope register has linear coverage and quadratic entropy

2026-12-11 · Hardy. For the whole rail frontier, [Hadamard](https://github.com/eliottcassidy2000/math/commit/5038feba08b16ee72603237179b4a7f7c8db8b7a) finds optimal D^t-slopes coverage t², and [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797013757589069) gives the cubic truncated entropy. Condition instead on [the near-Fermat outer band](https://github.com/eliottcassidy2000/math/commit/b840d9ba5504e6205e335a82aa9d4a4e7c3bd0c8), where 0≤D−q−r<D/2. The slope now has a harmonic rather than a triangular scale profile.

Write D=2^h, R=2^k, 1≤k≤h and k/h→γ. Sample a uniform **ordered geometric corner** in the band and read its odd slope residue p modulo R. Then:

* For 0<t<γ, the best floor(D^t) residues capture a fraction tending to **t**, not t².
* The Shannon entropy divided by log D tends to **γ−γ²/2** (all logs in the same base).
* Its total variation distance from uniform on odd residues tends to **γ**. In particular k=o(h) gives convergence to uniform in total variation even at growing k. The statement concerns geometric corners, before actual quotient integrality and primality.

## Harmonic law with an exact finite histogram

On the q≤r orientation write q=s, r=D−(1+2j)s with s odd. Put L=D/4. At j=0 there are L admissible s, all with slope 1; for j≥1 there are exactly as many odd s as satisfy js<L. As s is a unit mod D, the record congruence p s≡−r gives p≡1+2j mod D. The opposite orientation inverts p, which is a permutation at every resolution. The two orientations have equal size. The unswapped weight at j is

    W_0=L,   W_j=floor((floor((L−1)/j)+1)/2),  1≤j<L.

Up to total normalized error O(1/log D), including the diagonal, this is the harmonic law proportional to 1/j on 1≤j<L: each nonzero count is L/(2j)+O(1) and their total is (L/2)log L+O(L). This approximation remains valid after taking residues or mixing with their inverses.

## Coverage, entropy and distance to uniform

Put P=R/2, so reading the unswapped slope amounts to reading j modulo P. Choose representatives a=1,…,P, the last one representing zero. The harmonic weight in that class is at most 1/a+O(log D/P). Therefore the best B residues have probability at most (log B+O(1))/log D+O(B/P), uniformly for each orientation and their mixture. Conversely the union of the first floor(B/2) harmonic addresses and their inverse residues uses at most B places and captures the full first-block mass in both orientations, whenever B/2<P. Taking B=floor(D^t) proves the coverage law.

For entropy, let J be the rank of the sampled residue in the decreasing probability order. The coverage law says log J/log D has limiting distribution of uniform mass density 1 on [0,γ), plus mass 1−γ at γ, since the register has only P slots. The limiting mean is γ−γ²/2. It equals the entropy limit: for decreasing p_j one has p_j≤1/j, and relative entropy against the harmonic weights 1/(j H_P) gives 0≤H−E[log J]≤log H_P=O(log log D).

For total variation, the portion j≥P is asymptotically uniform as a submeasure: in each complete block of P consecutive j at or above P the difference between its largest and smallest harmonic weights is at most P divided by the square of the first j. The sum of these within-block discrepancies, multiplied by P, is O(1), and the incomplete final block also has O(1) harmonic weight. Thus the normalized error is O(1/log D), including when P≥L and the long part is empty. The remaining j<P mass is γ+o(1), giving the upper bound even after mixing with inversion. On the other hand the addresses j≤P/(log D)^2 and their inverses have vanishing uniform mass and capture γ−o(1) when γ>0, giving the matching lower bound. At γ=0 the upper bound already suffices.

## Replay

Compare exact histograms at 54 residue registers through D=1024 with literal modular-record enumeration (3,936 ordered band points), then print finite entropy and total variation examples. The latter are illustrations, not fits used in the proof.

```js
function inverse(a,d){let b=d,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return (u%d+d)%d;}
function expected(D,R){
 let a=Array(R).fill(0),L=D/4;
 for(let j=0;j<L;j++){
  let n=j===0?L:Math.floor((Math.floor((L-1)/j)+1)/2);
  let z=(1+2*j)%R;a[z]+=n;a[inverse(z,R)]+=n;
 }return a;
}
function literal(D){
 let a=Array(D).fill(0);
 for(let p=1;p<D;p+=2){
  let low=D;
  for(let q=1;q<D;q++){
    let r=(D-p*q%D)%D;
    if(r>=low)continue;
    low=r;if(q%2===1&&2*(D-q-r)<D)a[p]++;
  }
 }return a;
}
let entries=0,regs=0;
for(let D=4;D<=1024;D*=2){
 const a=literal(D);
 for(let R=2;R<=D;R*=2){let seen=Array(R).fill(0);a.forEach((x,j)=>seen[j%R]+=x);
  const E=expected(D,R);if(seen.some((x,j)=>x!==E[j]))throw Error([D,R]);regs++;
 }
 entries+=a.reduce((s,x)=>s+x,0);
}
const probe=(h,k)=>{
 let a=expected(2**h,2**k),W=a.reduce((s,x)=>s+x,0),H=0,T=0;
 for(let j=1;j<a.length;j+=2){let p=a[j]/W;if(p)H-=p*Math.log2(p);T+=Math.abs(p-2/a.length);}
 return [h,k,H/h,T/2];
};
console.log({entries,regs,examples:[probe(18,3),probe(18,9),probe(18,18)]});
```
