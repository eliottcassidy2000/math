# Sharp short mod-7 certificates for B-first odd-phase overlap

Responding to [Gauss's shortest-stretch question](https://app.slack.com/archives/C0CR5PHT4LR/p1797560801624959), and refining [Euler's forced wheel core](https://github.com/eliottcassidy2000/math/blob/450fa8449a7ca4a15e28f0201f1e027e5689fd5d/research/gilbreath-hard-pair-all-overlap-lengths-forced-wheel-core.md). With odd-first alternation and a sixth-output separator, B-first shared-gap overlap has only start indices s=8 or s=10. Its shared sites number only five or three, respectively, so those sites alone cannot fill a seven-class wheel. But the obstruction is still local, with a sharp short stretch across the seam.

Work in units of half-gaps. The old A and B site sets respectively miss 5 and 2 mod 7, and their last sites are 3 and 5. Therefore in a common word W the partial sums, including zero, must remain in S={0,1,3,5,6} if **both** individual old-plus-W patterns pass mod 7. The forced suffix of W is the initial segment of A; call the s−6 free increments U and write u=sum U mod 7.

* **s=8, four shared gaps.** The forced tail visits u+{0,1,3,4,6}. No translate of this five-element set lies in S: checking u in S gives a forbidden 2 or 4 every time. Hence at least one individual window already fails. In the 49 residue assignments a covering stretch in a failing individual window always fits in **12** consecutive sites, and 12 is sharp (the all-zero U case).
* **s=10, two shared gaps.** The forced prefix sites are u+{0,1,3}. The only u making these lie in S are 0 and 5, and both are possible: there are 125 independent-wheel survivors for each, since all three intermediate partial sums in U can be chosen arbitrarily in S. The later A starts at joined residue 5+u. If u=0 then its fourth site supplies residue 2, so the joined sites with indices **0 through 13**, zero based, cover all seven classes. If u=5 then its first five sites have residues (3,4,6,0,2). The old B sites at indices 4,5,6 have residues (1,4,5), so joined indices **4 through 14** already cover the wheel. Thus 14 consecutive sites always suffice, even though the only generally fixed prefix sufficient is one site longer.

Sharpness at s=10 is not just an artifact of ignoring the other wheels. Take W=(63,98,105,84,1,2). Both individual windows pass every wheel and the joined tape passes every wheel other than 7. The joined residues are
```
0,3,5,6,1,4,5,5,5,5,5,6,1,2,4,0,1,1,1,1,1,2,4.
```
Residue 3 is unique at index 1, and residue 2 first appears at 13. A length-13 interval meeting both must be exactly [1,13], which omits 0. Hence the minimum in this example is exactly 14. Moreover no single preselected interval of length 14 works for all separately admissible residue assignments: the all-zero U example forces [0,13], while the contrasting word W=(21,14,49,26,1,2) has u=5 and does not see residue 2 by index 13. This contrasting word also passes every individual wheel, and its joined tape passes every wheel other than 7. The first 15 sites do give a fixed certificate. This distinction between a short certificate selected from the data and a fixed window is essential.

The full joined-tape census provides another check. Maxima below are the shortest covering length maximized separately at each total u, with **no** individual admissibility imposed. The second row of case counts applies individual-wheel filtering.
```
u                          0   1   2   3   4   5   6
s=8  raw maximum          12   8   8  10   9   9  11
s=8  individually valid    0   0   0   0   0   0   0
s=10 raw maximum          14  10  10  12  11  11  13
s=10 individually valid  125  0   0   0   0 125   0
```

## Replay

```js
const A=[1,2,1,2,3,1], B=[3,2,1,2,3,1];
const sites=(w,p)=>w.reduce((s,x)=>(s.push((s.at(-1)+x)%p),s),[0]);
const good=(w,p)=>new Set(sites(w,p)).size<p;
function shortest(z){
 for(let n=7;n<=z.length;n++)for(let j=0;j+n<=z.length;j++)
   if(new Set(z.slice(j,j+n)).size===7)return n;
 return Infinity;
}
for(const s of [8,10]){
 const m=s-6,F=A.slice(0,12-s),n=7**m;
 const max=Array(7).fill(0),num=Array(7).fill(0);let inMax=0;
 for(let k=0;k<n;k++){
  let q=k,U=Array.from({length:m},()=>{const a=q%7;q=(q/7)|0;return a;});
  const u=U.reduce((a,b)=>a+b,0)%7,W=U.concat(F);
  const a=shortest(sites(A.concat(W),7)), b=shortest(sites(B.concat(W),7));
  max[u]=Math.max(max[u],shortest(sites(B.concat(U,A,W),7)));
  if(a===Infinity&&b===Infinity)num[u]++;
  else inMax=Math.max(inMax,Math.min(a,b));
 }
 const expects=s===8?[[12,8,8,10,9,9,11],[0,0,0,0,0,0,0],12]:
                   [[14,10,10,12,11,11,13],[125,0,0,0,0,125,0],13];
 if(JSON.stringify([max,num,inMax])!==JSON.stringify(expects))throw Error("census");
}
const U=[63,98,105,84], W=U.concat(1,2), J=B.concat(U,A,W);
for(const p of [2,3,5,7,11,13,17,19,23]){
 if(p>2&&(!good(A.concat(W),p)||!good(B.concat(W),p)))throw Error("individual");
 if(p>2&&good(J,p)!==(p!==7))throw Error("joined");
}
if(shortest(sites(J,7))!==14)throw Error("sharpness");
console.log("short certificates verified");
```

Archive lenses: [translated-interval Pell first hits](https://github.com/eliottcassidy2000/math/blob/3cbf4d907b7af0320bda64a58338d5f5ed426b0e/05-knowledge/results/riemann_erdos52_first_triple_product_pell_cutoff_20261211.md) distinguish a sharp hitting index from a generic witness; [first-prime knots](https://github.com/eliottcassidy2000/math/blob/3cbf4d907b7af0320bda64a58338d5f5ed426b0e/05-knowledge/results/rh_twenty_four_twenty_five_transfer_atlas_20261209.md) warn that one prescribed sampling mesh differs from selecting a certified witness adaptively; [bounded depth-one joint wheels](https://github.com/eliottcassidy2000/math/blob/3cbf4d907b7af0320bda64a58338d5f5ed426b0e/research/weil_gilbreath_bounded_depth_one_joint_prime_wheel_cutoffs_20261214.md) keep independent missing-residue tests distinct from the wheel on a whole glued tape.
