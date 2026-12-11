# Exact collision degrees for three Syracuse carry guards, for every fixed delay budget

Use the fixed-clock address A(a)=Σ_{r=1}^d 2^(d−r)(3/2)^(a_r) for 0≤a_1≤…≤a_d<k; powers of 2 are units modulo powers of 3. Let N_s(k,d) count unordered distinct word pairs equal modulo 3^(k+s). Euler gave the finite carry automaton and Riemann gave rational generating functions and the primitive Fourier correction. Here are sharp full-conductor degrees and constants simultaneously for *all* fixed d:

| Extra digits s | First possible d | Degree in k | Leading term of N_s(k,d) |
|---|---:|---:|---|
| 0 | 4 | d−3 | k^(d−3)/(d−3)! |
| 1 | 5 | d−4 | k^(d−4)/(d−4)! |
| 2 | 6 | d−6 | 1 at d=6; 6k^(d−6)/(d−6)! for d≥7 |

These are eventually polynomial counts; the constant at d=6 in the final row is eventually exact. There are no collisions below the first d in each row. The key is a finite certification in d, not only in k. This is a fixed-clock endpoint statement, not a Collatz convergence theorem.

## Strip two types of waiting

At used counts (i,j) and carry B, spending x,y delays adds c=2^(d−i)−2^(d−i−x)−2^(d−j)+2^(d−j−y). A move is allowed if 3 divides B+c, and then B'=2(B+c)/3. After k positions, the address difference is (3/2)^k B, so the final state is (d,d,B) with B nonzero and divisible by 3^s. For equal d exact rational equality is impossible for distinct words: the last term has unique smallest 2-adic valuation, recovering a_d, and removing it and dividing by two repeats this procedure.

Remove first the idle loops at B=0. The remaining path is finite in a bounded automaton: any nonempty move increases i+j; a nonzero-carry idle strictly decreases its absolute value; and all carries have modulus at most 2(2^d−1). If a remaining path has length l and has r+1 zero-carry visits counting the start, reinserting idles gives binom(k−l+r,r) paths for k≥l. It contributes degree r with leading coefficient 1/r!. Count ordered pairs in the automaton and divide by 2.

One can also strip the ordinary common single-delay transitions (i,i,0)→(i+1,i+1,0), reducing both d and r by one while leaving the deficit D=d−r and the terminal carry unchanged. Before such a deletion, the earlier coefficients scale together by 1/2; at this node B=0; the later coefficients are unchanged. A maximal-degree path never uses a common multiple delay in one zero-to-zero step at (i,i,0): splitting that step into single-delay steps keeps d and the terminal guard but strictly increases the degree.

In a fully reduced path, every complete zero-to-zero segment consumes at least three delays in total. Equality of the partial rational addresses across the segment means there must be at least one delay on each side. With one per side, comparing 3-adic valuations forces their positions equal, and comparing weights then forces equal starting counts. That is just the common unit transition already removed. The terminal nonzero segment consumes at least one more delay. Thus
```
              2d >= 3r+1  and  d <= 3D−1
```
for every reduced competitor. The second inequality makes a candidate deficit D certifiable by a finite table through d=3D−1, at arbitrary physical widths and original d.

Finally the only equal-count zero vertex of a reduced path is the start. At any later such vertex the two complete prefixes have equal rational addresses with identical delay counts, hence identical words by the backward decoding; their path would consist entirely of the excluded common moves. Therefore at specified original d, a reduced extremal path extends to exactly one extremal skeleton by prepending common unit moves, if the reduced d is at most the specified d. This fact gives the coefficient, not just the degree.

## Reduced certificate and replay

For s=0 only d=4 reaches deficit ≤3 (two ordered skeletons); for s=1 only d=5 reaches deficit ≤4 (two); for s=2 only d=6 and 7 reach deficit ≤6 (two and ten). None attains a smaller deficit. The searches through d=8,11,17 are exact by the proved budget and use this standalone integer replay.

```js
function count(d,s,r){
 const P=Array.from({length:d+1},(_,i)=>2**(d-i)),M=new Map();
 function f(i,j,b,a){
  if(a>0&&2*d-i-j<3*(a-(b!==0))+1)return 0n;
  const key=[i,j,b,a].join(",");if(M.has(key))return M.get(key);
  let q=BigInt(i===d&&j===d&&b!==0&&a<=0&&b%3**s===0);
  for(let x=0;x<=d-i;x++)for(let y=0;y<=d-j;y++){
   if(!b&&(!x&&!y||i===j&&x===y))continue;
   const v=b+P[i]-P[i+x]-P[j]+P[j+y];
   if(v%3===0)q+=f(i+x,j+y,2*v/3,a-Number(v===0));
  }
  M.set(key,q);return q;
 }
 return f(0,0,0,r);
}
const got=[];
for(let s=0;s<=2;s++){
 const D=[3,4,6][s],out=[];
 for(let d=1;d<=3*D-1;d++){
  const n=count(d,s,d-D);
  if(n){if(count(d,s,d-D+1))throw Error("lower deficit");out.push([d,Number(n)]);}
 }
 got.push(out);
}
if(JSON.stringify(got)!=="[[[4,2]],[[5,2]],[[6,2],[7,10]]]")throw Error("census");
```
