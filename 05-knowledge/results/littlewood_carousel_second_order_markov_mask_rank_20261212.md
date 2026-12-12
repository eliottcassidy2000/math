# Two-step mask memory changes Smith rank inside a fixed carousel norm band

Let a binary mask on the m projective slots of the adjacent-square carousel mark deleted comparisons by 1. Fix h deletions and j deleted runs, with both symbols present. The [deterministic norm expansion and Smith law](https://github.com/eliottcassidy2000/math/commit/5bb19552) give, in the same notation,
```
Λ = 4m/π − (π/(3m²))(13m−12(m−h)−6j) + O(m⁻³),
rank = 2 floor((m−B)/2),
B = # deleted runs of length 1 mod 3.
```
Thus a fixed (m,h,j) fixes the early norm band but not the rank. We show that memory one washes out exactly on this band, while memory two can change the typical rank by order m without changing that norm band.

## Exact circular source and factorization

For a full-support two-step transition table p(c|ab), give a labeled circular binary word weight ∏ p(c|ab) over all its cyclic triples. This is the periodic product-weight law; an ordinary open stationary word would have a different endpoint factor. Let A be the number of singleton one-runs, and C the number of singleton zero-runs. The triple counts are
```
010:A;    011,110:j−A;    111:h−2j+A;
101:C;    001,100:j−C;   000:m−h−2j+C.
```
Consequently within the band the entire word weight is a band-dependent constant times η₁^A η₀^C, where
```
η₁ = p(0|01)p(1|11) / [p(1|01)p(0|11)],
η₀ = p(1|10)p(0|00) / [p(0|10)p(1|00)].
```
Choose one of the j one-run starts uniformly as a mark. A marked word is encoded by the label of that start, the ordered positive composition of h into one-run lengths, and the ordered positive composition of m−h into zero-run lengths. Its weight factors between the two compositions. Therefore the deleted-run law, hence the exact conditional rank law, depends on η₁ alone, not η₀. For a one-step transition table both ratios equal 1, recovering the IID conditional composition with no asymptotic qualification.

Write η=η₁. The exact conditional probability generating function of B is
```
E[v^B | m,h,j] =
  [z^h](F(z)+(v−1)F_res(z))^j / [z^h]F(z)^j,
F(z)=η z+z²/(1−z),      F_res(z)=η z+z⁴/(1−z³).
```
Periodic words with nontrivial rotational periods cause no change: the argument marks positions in a labeled word, and every word has exactly j starts.

## Rank mean, fluctuations, and inversion of the memory parameter

Suppose j→∞ and h/j→μ>1 finite. Choose z∈(0,1) by zF′(z)/F(z)=h/j, using the current h,j. Equivalently let G have law proportional to ηz at length 1 and z^l at lengths l≥2, and then condition j independent G's to sum to h. Such z is unique by strict positivity of Var G and the range of the mean. With V=1_(G≡1 mod 3) and b=E V, the same conditional lattice Fourier calculation as in the [uniform carousel rank CLT](https://github.com/eliottcassidy2000/math/commit/5bb19552) gives
```
(B−jb)/√j  ⇒  Normal(0, Var V − Cov(V,G)^2/Var G).
```
The variance on the right is evaluated at the limiting parameter. For clarity, after Fourier inversion in the centered sum of G, the noncentral range is exponentially small by span one; on the 1/√j scale the joint Gaussian exponent in (G,V) integrates to this Schur complement. The tilt stays in a compact subset of (0,1) for fixed η and μ, with finite third moments uniformly there. The variance is positive since the bounded, nonconstant V cannot be affine in G. Rank differs from m−B only by a bounded parity correction. This uses the usual [conditional exponential-tilt principle](https://isl.stanford.edu/people/cover/papers/transIT/0483camp.pdf).

The dependence is strictly monotone. At fixed μ put d=μ−1. The tail G≥2 has geometric continuation z, so its mass is d(1−z). Given the tail, the resonant probability is z²/(1+z+z²). Hence
```
η = z[1−d(1−z)]/[d(1−z)²],
b = 1−d(1−z²)/(1+z+z²).
```
Both increase strictly with z on the feasible interval max(0,1−1/d)<z<1. The first follows by the monotone factors, and the derivative of the rational fraction in the second is −(1+4z+z²)/(1+z+z²)². Thus the asymptotic normalized resonant count in a known band identifies η. Larger singleton preference lowers the typical rank, not just the rank's variance.

For example set h=2j and m=4j. At η=1, z=1/2 and b=4/7; at η=4, z=2/3 and b=14/19. The two laws have the same early real norm band, but their typical ranks differ by (11/266)m+o(m). The second law can be realized by setting p(0|01)=4/5 and taking all other contexts unbiased. This is a statement about periodic two-step sources, not an assumption that Rule 30 rows are two-step Markov. The triple-count test describes exactly what that approximation would retain and what it would discard.

## Exact replay
```js
function check(m){
 const counts=new Map(),bases=new Map(),pred=new Map();
 const add=(M,k,v)=>M.set(k,(M.get(k)??0)+v);
 const znum=[5,8,7,5]; // P(0|ab) numerator; eta1=4, eta0=3/7.
 function comp(total,j,f,arr=[]){
  if(j===0){if(total===0)f(arr);return;}
  for(let x=1;x<=total-j+1;x++)comp(total-x,j-1,f,[...arr,x]);
 }
 for(let mask=1;mask<(1<<m)-1;mask++){
  const s=i=>mask>>((i+m)%m)&1;
  let h=0,j=0,a=0,b=0,B=0,W=1n;
  for(let i=0;i<m;i++){
   const p=s(i-1),q=s(i),r=s(i+1);
   h+=q; a+=+(p===0&&q===1&&r===0); b+=+(p===1&&q===0&&r===1);
   const u=znum[2*p+q];W*=BigInt(r?10-u:u);
   if(!p&&q){j++;let l=1;while(s(i+l))l++;B+=+(l%3===1);}
  }
  const key=h+","+j,nu=W*(7n**BigInt(b)),de=(4n**BigInt(a))*(3n**BigInt(b));
  if(bases.has(key)){const [u,v]=bases.get(key);if(u*de!==v*nu)throw Error("tilt");}
  else bases.set(key,[nu,de]);
  add(counts,[h,j,a,b,B].join(","),j);
 }
 for(let h=1;h<m;h++)for(let j=1;j<=Math.min(h,m-h);j++)
  comp(h,j,x=>comp(m-h,j,y=>add(pred,[h,j,x.filter(v=>v===1).length,
   y.filter(v=>v===1).length,x.filter(v=>v%3===1).length].join(","),m)));
 if(counts.size!==pred.size||[...counts].some(([k,v])=>pred.get(k)!==v))throw Error("composition");
 return [2**m-2,counts.size];
}
const a=[4,5,6,7,8,9,10,11,12,13,14].map(check);
console.log(a.reduce(([x,y],[p,q])=>[x+p,y+q],[0,0]));
```
Across m=4,…,14, this checks the exact tilt on 32,730 nonconstant circular words and verifies 702 nonempty joint composition histogram cells.
