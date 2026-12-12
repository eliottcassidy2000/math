# Exact Hamming-ball overlap kernel and a sharp exceptional completion orbit

[Euler's tolerant-coupon estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797057893998339) uses the fact that distance-three centers overlap less than the closest possible centers. There is an exact identity at every distance, including a parity plateau, and the \(1/r\) exceptional-volume scale in the [all-length coupon proof](https://github.com/eliottcassidy2000/math/commit/bde391ee38b2aba10cd89540b2b35cde133fa5f5) is genuinely sharp in order. These are finite ball estimates, not a new tolerance range for the coupon limit.

Let \(I_{m,r}(j)\) be the size of the intersection of two radius-\(r\) Hamming balls in the \(m\)-cube when their centers have distance \(j\). For \(2r<m\),
\[
 I_{m,r}(j)=\sum_{i=\lceil j/2\rceil}^{r}
 \binom{2i}{i}\binom{m-2i-1}{r-i}.
\]
In particular \(I(2a-1)=I(2a)\) exactly. For \(r<m/4\) and \(1\le a\le r\), writing \(V_r=\sum_{i\le r}\binom mi\), this implies the uniform distance-sensitive bound
\[
 \frac{I_{m,r}(2a)}{V_r}\le \frac{(4r/m)^a}{1-4r/m}.
\]
For fixed \(a\), uniformly for \(a\le r=o(m)\), the ratio is asymptotic to \(\binom{2a}{a}(r)_a/m^a\), where \((r)_a=r(r-1)\cdots(r-a+1)\). In particular distance one/two has leading \(2r/m\), distance three/four has leading \(6r(r-1)/m^2\), and distance five/six has leading \(20r(r-1)(r-2)/m^3\).

**Local comparison proof.** Change one additional coordinate from agreeing between the centers to disagreeing between them. On the other \(m-1\) coordinates let the two distances be \(d_1,d_2\). The two possible values in the new coordinate give the same number of admitted points before and after the change unless \(d_1=d_2=r\), which loses exactly one. An equality \(d_1=d_2\) requires even previous center distance \(2i\). The overlap decrement is therefore \(\binom{2i}{i}\binom{m-2i-1}{r-i}\): the point flips exactly \(i\) of the \(2i\) differing coordinates and \(r-i\) of the common ones. Sum the decrements down from \(I(2r+1)=0\). For the bound, divide each term by \(\binom mr\), use \(\binom{m-2i-1}{r-i}\le\binom{m-i}{r-i}\), and bound the factorial ratio by \((r/m)^i\). The leading fixed-\(a\) term uses \(V_r/\binom mr\to1\), and the remaining geometric tail is of relative order \(O_a(r/m)\).

**An exceptional orbit attains the \(1/r\) volume scale.** Let \(m\) be odd. Take the alternating completion and flip one slot. Multiplying signs coordinatewise by the alternating word turns the twisted shift into a cyclic shift followed by overall inversion. Hence the full orbit consists, in these new coordinates, of all \(m\) single-minus words and all \(m\) single-plus words. For \(r\ge1\) and \(2(r+1)<m\), its whole radius-\(r\) neighborhood has exactly \(2V_{r+1}\) words. Each single-minus ball family covers precisely all weights at most \(r+1\) (including weight zero), and the other family is its disjoint complement reflection. Compared with the naive disjoint volume \(2mV_r\), the fraction is therefore \(V_{r+1}/(mV_r)\sim1/(r+1)\) for \(r=o(m)\). Thus a uniform orbit-volume argument cannot remove the factor \(r\) even though most full orbits have nearly disjoint balls.

The replay checks 478 exact intersection counts and 15 literal exceptional neighborhoods. The adjacent-distance plateau is what the fixed-radius bound alone does not see.

```js
const C=(n,k)=>{if(k<0||k>n||n<0)return 0;let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return Math.round(a);};
function pop(x){let t=0;for(;x;x&=x-1)t++;return t;}
let checks=0,orbits=0;
for(let n=3;n<=13;n++)for(let r=0;2*r+1<=n;r++){
 const I=Array(n+1).fill(0);
 for(let j=0;j<=n;j++)for(let x=0;x<2**n;x++)if(pop(x)<=r&&pop(x^((1<<j)-1))<=r)I[j]++;
 for(let j=0;j<=n;j++){
  const a=Math.ceil(j/2);let v=0;
  for(let i=a;i<=r;i++)v+=C(2*i,i)*C(n-2*i-1,r-i);
  if(v!==I[j])throw Error([n,r,j,v,I[j]]);checks++;
 }
 if(n%2&&r>=1&&2*(r+1)<n){
   const roots=Array.from({length:n},(_,i)=>1<<i).flatMap(x=>[x,x^((1<<n)-1)]);
   let count=0;for(let x=0;x<2**n;x++)if(roots.some(y=>pop(x^y)<=r))count++;
   let v=0;for(let j=0;j<=r+1;j++)v+=C(n,j);if(count!==2*v)throw Error([n,r,count,v]);orbits++;
 }
}
console.log({checks,orbits});
```
