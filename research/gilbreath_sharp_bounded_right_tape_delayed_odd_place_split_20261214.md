# Sharp right-half-gap caps for one delayed odd-place split

A [full boundary sign codebook](https://github.com/eliottcassidy2000/math/blob/eb3b315175ef400aebec21f0b19b17ae55582e69/research/gilbreath_one_edge_exact_branch_capacity_actual_prime_octet_20261214.md) costs an exponentially large right half-gap. A single delayed split of **all odd places** is different. In the integer model its exact largest right half-gap does not grow with depth.

Let d≥3 and let M have odd part m>1. Choose positive left seeds a distance M apart, and a common length-d positive integer right tape. Require the first d−2 left comparisons to agree and be strict, a strict opposition at step d−1, and positive apices at depth d of which one is divisible by m and the other is coprime to m. The least possible maximum entry of the **right tape**, not counting the two varying seeds, is

- **m+2** if M is odd;
- **(m+3)/2** if M is even.

This is a refinement of the [reflected-carry valuation card](https://github.com/eliottcassidy2000/abstract-structures/blob/481e5930e5501c643f272cd2e7e023ec43f596f4/cards/marked-ray-escape/gilbreath-reflected-carry-next-driver-odd-valuation.md), and leaves open actual prime run bounds.

## Lower bound

The shared strict prefix preserves distance M. Just before the split the lower track is positive. Denote by A the splitting driver, u the outgoing distance from the lower incoming track, and b the last driver. Then A≥u+1, the other outgoing distance is M−u, and the positive apices are |u−b| and |M−u−b|. Necessarily b≥1, since at b=0 the two outputs are opposite mod m. If the maximal top entry of the right tape is C, every positive-depth right entry is at most C−1: the first difference row has this bound, and absolute differences of nonnegative bounded entries do not increase their maximum. Both A and b are positive-depth entries.

If M=m is odd, neither u nor M−u reaches m. For the difference with b to have positive magnitude divisible by m, we need b≥m+1, so C≥m+2. If M is even, either |u−b|≥m, which already forces max(u+1,b)≥m+1, or M−u−b is divisible by m, hence u+b≥m. In the latter case max(u+1,b)≥(m+1)/2, giving C≥(m+3)/2. This lower bound did not assume an all-falling prefix or restrict inner comparisons.

## Sharp tapes

Take the d−2 initial right entries all equal to 1. The last two right entries are `1+A,1+A` for odd d and `1+A,1` for even d. The right edge driver is `1,0,...,0,A,A`. After the first difference, the last two entries are A and either 0 (odd d) or A (even d). Above them the left part is zero, so the last entry subsequently alternates between 0 and A until the final driver A. More explicitly, the terminal entry evolves d−2 times by z↦|z−A|.

Use seeds 1+A−u and 1+A−u+M. The first d−2 comparisons subtract 1 and then zeros, staying strict. The two last steps yield:
- M=m odd: u=1 and A=m+1, giving apices m and 2.
- M even: u=(m−1)/2 and A=(m+1)/2, giving apices 1 and M−m.

These attain the two lower bounds and give common square and divisibility readings immediately before the final fold, where the residues are u and −u mod M.

## Why the fixed cap cannot just be transferred to prime packets

For each fixed d one can make an admissible prime pattern with a related three-valued tail. Choose A>1 with A≡1 mod m and divisible by every prime ≤d+2 not dividing m. Choose K>A divisible by 2M and all primes ≤d+2. Use d−2 copies of K, then K+A, then K−A for odd d or K for even d. The driver is K, then zeros, then A,A. In the odd case the terminal entry of row one is 2A and applying z↦|z−A| an odd number of times gives A. Choose seeds K+A−1 and K+A−1+M. The apices are positive if A>M, which can be imposed, and are 0 and 2 mod m. At each q|m the cumulative prime-offset residues are only 0 and 2, because the final −A cancels the +A if it is present. At every other odd prime ≤d+2 the constant right offsets do not move and there are at most two classes. All offsets are even. Thus the pattern is admissible, and the [CRT hole-cover argument](https://github.com/eliottcassidy2000/math/blob/ab5e3bda7677f57738e9f4b1b7830aee28aa717b/research/gilbreath_depth_eleven_delayed_odd_divisibility_carry_20261214.md) would make each packet consecutive under Dickson.

But the plateau itself has d−1 specified primes in arithmetic progression of step 2K. At any odd prime q≤d−1 with q∤K, the progression hits every residue mod q. Consequently the pattern cannot even be admissible unless every such q divides K. Actual positive prime packets above d−1 obey the same necessity. The obstruction to an indefinitely shallow prime-gap cap for this construction comes from the plateau, not from the fold. This is not a claim that different bounded-cap prime tapes cannot have long finite delays.

## Exact replay

```js
function rows(g){
 const out=[g[0]];while(g.length>1){g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));out.push(g[0])}return out
}
function sharp(M,d){
 let m=M;while(m%2===0)m/=2;
 const [u,A]=m===M?[1,m+1]:[(m-1)/2,(m+1)/2];
 const g=[...Array(d-2).fill(1),1+A,1+(d%2?A:0)];
 const B=rows(g),s=1+A-u;
 let x=s,y=s+M;
 for(let i=0;i<d-2;i++){
  if(!(x>B[i]&&y>B[i]))throw Error("prefix");
  x-=B[i];y-=B[i];
 }
 if(B[d-2]!==A||B[d-1]!==A||!(x<A&&y>A))throw Error("driver");
 const G=Math.abs(A-u),H=Math.abs(A-(M-u));
 if(!G||!H||!(G===m&&H===2||G===1&&H===M-m))throw Error("apex");
 let opt=Infinity;
 for(let v=1;v<M;v++)for(let b=1;b<=A;b++){
  const x=Math.abs(v-b),y=Math.abs(M-v-b);
  if(x&&y&&((x%m===0)!==(y%m===0)))opt=Math.min(opt,1+Math.max(v+1,b));
 }
 if(opt!==1+A||Math.max(...g)!==opt)throw Error("threshold");
 return [M,d,g,s,G,H,opt];
}
for(let M=3;M<=96;M++){let m=M;while(m%2===0)m/=2;if(m===1)continue;for(let d=3;d<=40;d++)sharp(M,d)}
console.log(sharp(3,12),sharp(6,12),sharp(15,9),sharp(60,9));
```
