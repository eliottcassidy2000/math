# Exact one-step fiber spectrum of the left-moving Rule 30 frame

Take the width-w left-edge frame with zero padding below index zero,
```
F_w(x)_j = x_(j−2) XOR (x_(j−1) OR x_j),      0≤j<w.
```
For a uniform desired output word, let h_k(w) count words with exactly k predecessors in that same width. This concerns the frame used for the left wing of the [Rule 30 fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md). It is not the ring or two independently variable walls, and it does not address the single-seed center-column prizes.

Write z for the width generating variable and E=1−z−2z³. Then the generating functions H_k=Σ_w h_k(w) z^w are:
```
H_0 = (z²−z³−z⁵) / ((1−z)(1−2z)E)
H_1 = (1−z²−z³−z⁴) / ((1−z)E)
H_2 = z² / E
H_3 = (z³+z⁴) / ((1−z)E)
H_4 = z⁵ / ((1−z)(1−2z)E).
```
No larger fiber occurs. In particular h_1−h_3=2 at every positive width, h_0−h_4=2^(w−1)−1, and the attainable fraction tends to 1/4. As w grows, almost every attained output has four preimages: the fraction of all words with one, two or three preimages is Θ((λ/2)^w), where λ is the positive root >1 of λ³−λ²−2=0 (about 1.6956). This is a precise wall mass balance, not merely a reset bound.

## Four terminal guesses, one shared wall check

Given the output from right to left, guess the two rightmost input bits. For one output bit y and state s=2a+b, backwards scanning sends
```
s -> 2*(y XOR (a OR b))+a .
```
After the scan one must be in state 00, enforcing both left padding bits. Count multiplicities of the four guesses as they merge. The initial vector is (1,1,1,1); at the last step its 00 entry is the fiber size. For width one the fictitious terminal pair contains one padding bit and the same final check enforces it. Width zero is the single empty word with one preimage.

The 25 reachable vectors give a small integer matrix M counting the two labeled transitions. The compact certificate below checks its exact denominator via Newton traces, then checks each claimed rational series from Cayley–Hamilton. In particular this is an all-width proof, not an extrapolation from the first few histograms. The exponential rate follows from the rational series: 1/E has the simple dominant positive pole 1/λ (the allowed lengths 1 and 3 have gcd one); H_2 already has that rate with positive leading coefficient. The other two intermediate classes have no larger pole. The two balance identities follow by subtraction. The same cubic seen in [the reset-time renewal bound](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_rule30_raw_growing_depth_reset_renewal_20261211.md) reappears in the exact fiber spectrum, but the equality of the one- and three-fiber counts up to two needs the marked wall check. Compare [the separate ring-and-wall rescue calculation](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-ring-orphans-wall-rescue-three-count-identity.md).

```js
const G=(y,s)=>((y^Number(s!==0))<<1)|(s>>1);
const K=v=>v.join(","), first=[1,1,1,1], S=[first], ix=new Map([[K(first),0]]), target=[];
for(let i=0;i<S.length;i++){
 target[i]=[0,1].map(y=>{
  let v=[0,0,0,0];S[i].forEach((m,s)=>v[G(y,s)]+=m);
  let a=K(v);if(!ix.has(a)){ix.set(a,S.length);S.push(v);}
  return ix.get(a);
 });
}
const n=S.length;
if(n!==25)throw Error("reachable states");
const M=Array.from({length:n},()=>Array(n).fill(0n));
target.forEach((to,i)=>to.forEach(j=>M[j][i]++));
function mul(A,B){
 let C=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i][j])
  for(let k=0;k<n;k++)if(B[j][k]) C[i][k]+=A[i][j]*B[j][k];
 return C;
}
let P=M,tr=[0n],D=[1n];
for(let i=1;i<=n;i++){
 tr.push(P.reduce((m,r,j)=>m+r[j],0n));P=mul(M,P);
 let u=0n;for(let j=1;j<=i;j++)u+=D[i-j]*tr[j];
 if(u%BigInt(i))throw Error("Newton division");
 D.push(-u/BigInt(i));
}
while(!D.at(-1))D.pop();
if(String(D)!=="1,-5,9,-12,23,-29,23,-30,28,-12,12,-8")throw Error("denominator");
let h=[],v=Array(n).fill(0n);v[0]=1n;
for(let w=0;w<=n+12;w++){
 h[w]=Array(5).fill(0n);S.forEach((s,i)=>h[w][s[0]]+=v[i]);
 v=M.map(r=>r.reduce((s,x,i)=>s+x*v[i],0n));
}
const Z=[[0,0,1,-1,0,-1],[1,0,-1,-1,-1],[0,0,1],[0,0,0,1,1],[0,0,0,0,0,1]];
const A=[1,-4,5,-4,6,-4],B=[1,-2,1,-2,2],C=[1,-1,0,-2];
const F=[A,B,C,B,A];
const prod=(a,b)=>{let r=Array(a.length+b.length-1).fill(0n);
 a.forEach((x,i)=>b.forEach((y,j)=>r[i+j]+=BigInt(x)*BigInt(y)));return r;};
for(let k=0;k<5;k++){
 let left=prod(Z[k],D), N=h.slice(0,n).map((_,i)=>D.slice(0,i+1).reduce((v,x,j)=>v+x*h[i-j][k],0n));
 let right=prod(N,F[k]);
 for(let i=0;i<Math.max(left.length,right.length);i++)
  if((left[i]??0n)!==(right[i]??0n))throw Error("series "+k);
}
console.log("Width generating functions certified.");
```
