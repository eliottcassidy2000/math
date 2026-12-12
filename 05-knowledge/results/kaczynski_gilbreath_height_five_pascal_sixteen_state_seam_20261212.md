# Height-five Gilbreath spikes: an exact 16-state two-sided Pascal seam

[Euler's spike rule](./euler_fibonacci_pascal_spike_tournament_tape_and_lonely_runner_20261212.md) reduces survival of a height-h spike past a binary guard to at most h−2 ones on the mod-two Pascal output rail. At height **5** there is now an all-depth formula for dyadic width n=2^d, d≥1. With m=2^(d−1), the number with **exactly three** rail ones is
```
binom(m,3) + [9·5^d+10·4^d−30·3^d−235+240d]/360.
```
Add Euler's height-four count binom(m,2)+m+(3^(d−1)+3)/2 to obtain the number that keep the spike above one. Totals at widths 8,16,32,64 are 24,125,827,6058. A direct non-dyadic census gives **612** at width 27, with rank-of-rail-weight buckets 1,14,112,485. This describes the bounded binary sea, not prime-gap Gilbreath.

## Break the rail at its parity seam

An output one at rail address j contributes to inverse-Pascal entry u exactly when j is a binary submask of u. For the adjacent input pair indexed by v, separate the output support into its even and odd halves. Let E(v) be the XOR of submask indicators of the even half-addresses and O(v) the corresponding XOR from the odd ones. The pair reads
```
(E(v), E(v) XOR O(v)).
```
If the three rail ones are all odd, every such support works and gives binom(m,3). If an odd number of rails is even, then at the final pair v=m−1 every submask is present: E=1 and O=0, violating the guard. Hence the only other case is **two even rails** 2b,2c (b≠c) and one odd rail 2a+1.

Within a pair, E(v)=1 must imply O(v)=1. Testing v=b and v=c when incomparable, or the smaller submask when nested, shows this is equivalent to a being a submask of b AND c. Across successive pairs, a violation is then precisely a transition E(v−1)=0 to E(v)=1 while a lies in the submasks of v−1. The boundary at m has no successor, so only increments within m are considered.

## Which carry levels need a mark?

Consider a carry at bit j (the lowest set bit of v). The lower bits of v−1 are all one, its bit j is zero, and the higher bits agree with v. For R=b,c record:
- r_R, its bit at j;
- l_R, whether R has any lower one;
- h_R, whether the higher bits of R are all present in the chosen upper address.

Its two submask indicator values are h_R(1−r_R) and h_R(1−l_R), respectively. Any transition of E from 0 to 1 has a contributing R at one of the two sites, since at least one submask indicator is then one. Because a is a submask of both R values, all higher bits required by a are automatically present; its lower bits are automatically present in v−1. Thus a blocks this potential failure exactly by containing bit j.

Both higher indicators can be one. Just b can be one iff the high part of c is not contained in the high part of b, and vice versa. It follows that bit j must be set in a if at least one of these tests holds:
1. r_b=r_c and l_b≠l_c;
2. r_b=1, l_b=0, and c has a higher bit absent from b;
3. r_c=1, l_c=0, and b has a higher bit absent from c.

If bit j is required but not common to b and c, this pair contributes nothing. If it is required and common there is one choice for a_j. If not required there are two choices when common and one otherwise. This is the sharp two-way carry mark: the lower word says whether a bit has been seen, the upper word says which of two possible submask containments survives.

## Finite transfer and exact closed form

Scan the d−1 bits of the half-addresses from low to high. The state is two bits of lower occupancy plus two bits recording directed differences in the current-and-higher suffix. When selecting b_j,c_j, guess the next higher-only difference state and require that adjoining the current directed differences recreate the previous state. For any completed pair the guess sequence is unique. Initial lower occupancy is empty and initial difference nonzero; final difference is zero. This is a **16-state** integer matrix A. The tally counts ordered (b,c), so divide by two.

For the initial row u the exact identity
```
u (A−5I)(A−4I)(A−3I)(A−I)^2 = 0
```
is checked below on the 16 entries, not inferred from a numerical sequence. With the first five values 0,1,4,18,89 at d=1,...,5, the closed formula follows for all d. The factor five is an actual transition mode of this small carry interface, not a regrouping of the earlier ternary factor.

```js
const A=Array.from({length:16},()=>Array(16).fill(0n));
for(let l=0;l<4;l++)for(let g=0;g<4;g++)
for(let b=0;b<2;b++)for(let c=0;c<2;c++)for(let h=0;h<4;h++){
 const lb=l&1,lc=l>>1;
 const diff=(b&&!c?1:0)|(c&&!b?2:0);
 if((h|diff)!==g)continue;
 const bad=(b===c&&lb!==lc)||(b&&!lb&&(h&2))||(c&&!lc&&(h&1));
 const w=bad?(b&&c?1:0):(1+(b&&c?1:0));
 A[4*l+g][4*(l|b|(c<<1))+h]+=BigInt(w);
}
const step=v=>A[0].map((_,j)=>v.reduce((z,a,i)=>z+a*A[i][j],0n));
const u=Array(16).fill(0n);for(let s=1;s<4;s++)u[s]=1n;
const P=[-60n,167n,-166n,72n,-14n,1n];
let v=u.slice(), r=Array(16).fill(0n), init=[];
for(let d=0;d<P.length;d++){
 for(let i=0;i<16;i++)r[i]+=P[d]*v[i];
 if(d<5)init.push(v.filter((_,i)=>i%4===0).reduce((s,x)=>s+x,0n)/2n);
 v=step(v);
}
if(r.some(x=>x!==0n)||init.join()!=='0,1,4,18,89')throw Error('carry recurrence');
function bucket(n,k){
 let out=0;const S=[];
 function go(i){
  if(S.length===k){
   let p=0;
   for(let j=0;j<n;j++){
    const b=S.reduce((s,t)=>s^+((j&t)===t),0);
    if(p&&b)return;p=b;
   }
   out++;return;
  }
  for(let t=i;t<=n-k+S.length;t++){S.push(t);go(t+1);S.pop();}
 }
 go(0);return out;
}
if([0,1,2,3].map(k=>bucket(27,k)).join()!=='1,14,112,485')throw Error('27 census');
```

Archive routes: [curried Zeckendorf seams](./curried_euler_zeckendorf_seam_20261209.md) suggested retaining both directions of the interface; [the signed Fibonacci block read](./kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md) suggested prefix/suffix rather than one global digit count; [the old literal Turing certificate](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75) suggests testing the finite control identity itself rather than curve-fitting its output.
