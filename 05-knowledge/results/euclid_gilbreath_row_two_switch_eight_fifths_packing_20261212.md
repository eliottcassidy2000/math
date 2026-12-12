# A second-row hidden switch packs at the sharp exponent 8/5

The first-row one-point switches [cannot beat k log² k](https://github.com/eliottcassidy2000/math/commit/1787bdd782f270f6153d0009df4ccad14363599f). Waiting one more row changes the answer: this explicit family packs k independent switches in **Theta(k (log k)^(8/5))** span with admissible union. The switch moves only one point, preserves the entire half-gap parity word, and is erased exactly at the second half-gap difference. The lower bound is for the displayed family with union admissibility, not all switches erased at that row.

## A full-dimensional erasing cone

Take half-gap word
\[
 g=(a,b,c,d,e,c),\qquad d=2b-a,\qquad t=2(d-c),
\]
and switch it to
\[
 \widetilde g=(a,b,c+t,d-t,e,c).
\]
The sum is unchanged and t is even, so this is a one-point move with unchanged half-gap parity. In an open cone around (a,b,c,e)=(1,4,5,8), the words stay positive, their difference signs stay the same as at that seed, and the changed pair is nontrivial. At the seed the two words are (1,4,5,7,8,5) and (1,4,9,3,8,5). Their first difference rows are (3,1,2,1,3) and (3,5,6,5,3), and both second rows are (2,1,1,2).

This equality holds on the entire cone, not just at the seed. In its two strict signed branches the first rows are
\[
 (b-a,c-b,d-c,e-d,e-c),\qquad
 (b-a,c+t-b,c-d+2t,e-d+t,e-c).
\]
Using the seed signs for their second differences, the four equalities reduce to t=4b−2a−2c, t=2(d−c), t=2(d−c), t=2(d−c). These are the defining relations. All comparisons through row two are strict at the seed. The two common guard gaps on each side contain every length-three window that touches the changed pair, so adding arbitrary identical exterior words cannot change the row-two equality. Independently chosen disjoint copies give the same parity and the same full integer trajectory from row two onward.

## Rank density

In normalized coordinates the union of the eight sites is
\[
 x+\{0,\ a,\ a+b,\ a+b+c,\ -a+5b-c,\ 3b+c,\ 3b+c+e,\ 3b+2c+e\}.
\]
Ordinary offsets are twice these coordinates. For subsets of size 1 through 8, the minimum coefficient ranks in variables (x,a,b,c,e) are respectively
\[
                    1,2,3,3,4,4,5,5.
\]
Thus the largest size/rank ratio is 8/5, attained by the full family. Every fixed prime p<=8 has no local obstruction for the family because all parameters can be chosen zero modulo p; scaling the open box and taking multiples of 210 realizes this with all eight sites distinct. The [affine motif packing theorem](https://github.com/eliottcassidy2000/math/blob/69678e5b5b653a6c15bc7d807795902366b3bc3d/05-knowledge/results/riemann_admissible_affine_motif_packing_rank_density_law_20261212.md) therefore gives the asserted sharp exponent within this family. The upper bound uses boxes of length O(log^(8/5) k): for s exact coincidences between two candidates the matching equations have rank at least 5s/8, so the arithmetic gain (log k)^s is paid by the loss in degrees of freedom. The lower bound sieves the full eight-site bank.

Replay for the rank lower bounds (a modular rank is a rational rank lower bound; the full rank is at most five):
```js
const A=[[1,0,0,0,0],[1,1,0,0,0],[1,1,1,0,0],[1,1,1,1,0],
         [1,-1,5,-1,0],[1,0,3,1,0],[1,0,3,1,1],[1,0,3,2,1]];
function rank(B){B=B.map(x=>x.slice());let r=0;
 for(let j=0;j<5&&r<B.length;j++){let i=r;while(i<B.length&&B[i][j]%101===0)i++;
  if(i===B.length)continue;[B[r],B[i]]=[B[i],B[r]];
  for(let k=r+1;k<B.length;k++){const x=B[k][j],y=B[r][j];
   for(let l=j;l<5;l++)B[k][l]=(y*B[k][l]-x*B[r][l])%101;}r++;
 }return r;
}
const m=Array(9).fill(10);
for(let z=1;z<256;z++){
 const B=A.filter((x,i)=>(z>>i)&1);
 m[B.length]=Math.min(m[B.length],rank(B));
}
if(m.slice(1).join()!=="1,2,3,3,4,4,5,5")throw Error("rank");
```
