# Sharp vertex thresholds for arbitrarily high seam interactions

On a tournament with a reversing involution, a seam is the arc between two mates. For r selected seams let ΔH be the alternating sum of full Hamilton path counts, with sign (-1)^(r−|S|) for flipping S.

**Theorem (r ≥ 2).** On 2r vertices ΔH is identically zero over the integers. For every r, there is a board on 2r+1 vertices with ΔH ≡ 4 mod 8, and a fixed-point-free board on 2r+2 vertices with the same nonzero interaction bit. These are sharp minimum orders (overall and with fixed-point-free involution). In particular, the mod-8 interaction is not a bounded-degree function of the seam switches, even though [the middle switches alone have degree two](https://github.com/eliottcassidy2000/abstract-structures/blob/1591b093aba55d9380dfcc474fe37f4ab8d403fa/abstract-concepts/chan-pak-center-switch-quadratic-fibers.md). This gives explicit sharp witnesses for [Hardy's mixed-seam formula](https://github.com/eliottcassidy2000/math/blob/3af553c6454ebb2453463e931bda100aba20c308/research/hardy-chan-pak-all-mixed-seam-responses-mod-eight.md), not exact integer Chan–Pak coverage.

## Coverage by a cycle packing

Use the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569): every vertex-disjoint packing of simple directed odd cycles of length at least three contributes 2 per cycle, with weight 1 for the empty packing. In the alternating sum, packings not using all selected seams cancel. In any surviving packing the endpoints of each selected seam lie in the same cycle. With precisely 2r vertices, every cycle consists of pairs and is therefore even, giving exact zero. With 2r+1 vertices, only a single Hamilton cycle using all selected seams can survive. With 2r+2 vertices, a surviving single cycle must use exactly one extra vertex. A surviving two-cycle packing must use one extra vertex per cycle. The latter cannot be fixed by the mirror: it would have to exchange the cycles, and the mate of a cycle using a seam also uses that seam. Thus the two-cycle terms pair off with identical sign, contributing zero mod 8.

## Odd-order witnesses

Label the r selected pairs 1,…,r with endpoints 0 and 1. Start each seam 1→0 and let s_i=1 flip it. For i<j, endpoint a(i,j) in pair i beats both endpoints of pair j, and they beat the other endpoint of i. Set a(i,j)=0 everywhere except a(1,r)=1 when r≥3. The center c loses to endpoint 0 of every pair and beats endpoint 1. Swapping all mates and fixing c is a reversing involution for every seam setting.

A spanning cycle using every seam is specified by the order of its pairs starting after c and the s_i. Either an incoming or an outgoing link between i and j imposes the identical condition s_i=a(i,j) when i<j: endpoint s_i is the exit, and its mate is the entry. The links to and from c each require the adjacent pair's s_i=0. A pair not tested by any link gives a cancelling free bit. An untested pair is exactly a strict interior local maximum of the order, so the surviving orders decrease to 1 and then increase. Every pair except 1 has one test; pair 1 has two. All the tests require 0 except possibly those involving the link 1–r. That exceptional link makes the two tests at 1 incompatible (r≥3). Of the 2^(r−1) V-shaped orders exactly two use that link: the side containing r is then the singleton r. Each remaining order forces the all-zero seam setting, of sign (-1)^r. Hence ΔH is exactly 4 for r=2 and (-1)^r(2^r−4) for r≥3.

## Even-order witnesses

Use a(i,j)=0 everywhere and replace c by a new, unselected pair c₀,c₁. For i>1 both extra vertices lose to endpoint 0 and beat endpoint 1. For pair 1 let c₀ beat both ends and both ends beat c₁. Either orientation of the extra seam works. This is again self-converse by mate swap.

Among single cycles using c₀, those with pair 1 not at either end of the order retain the previous V test. There are 2^(r−1)−2 orders. A last pair of 1 is now impossible. If 1 is first, the initial link is free, but the first interpair link tests 1; every pair is tested iff the rest of the order increases. (Any descent after an ascent makes an untested interior local maximum.) This gives just one additional order, again forcing all s_i=0. The mirror bijection to the c₁ cycles preserves the signs. Single cycles therefore contribute 4(-1)^r(2^(r−1)−1), and the two-cycle contribution vanishes modulo 8 as above.

### Exact even-order coefficient

The two-cycle contribution can also be summed. Choose the k−1 other seams joining seam 1 in its component (1≤k<r). There are two choices of extra vertex for that component, with identical counts by reflection. That component has 2^(k−1)−1 surviving pair orders by the preceding argument, including zero when k=1. The other component has 2^(r−k−1) (both of its endpoint links test normally). The reversal sign is (-1)^r in each case, since all constraints across both components force all seam bits to zero. Consequently the even witness has **ΔH=(-1)^r(4^r−4·3^(r−1))**, independent of the extra seam. Indeed the two-cycle term, with the common sign removed, is
```
8 sum_{k=1}^{r−1} binom(r−1,k−1)(2^(k−1)−1)2^(r−k−1)
 = 4^r − 4·2^(r−1) − 4·3^(r−1) + 4.
```
Adding the single-cycle contribution cancels the 2^(r−1) term and the constant. This matches the integer replay, not just its residues.

The V test is the same smaller-owner principle used in the [owner-tournament fold](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md), but here the alternating sum filters **full** paths via cycle packings. It also complements the [signed-component factorization](https://github.com/eliottcassidy2000/abstract-structures/blob/d994788660c63fd4219afd46a4c60bf9e1ae22dd/abstract-concepts/chan-pak-mirror-cycle-orbit-signed-component-factorization.md): all r seams can enter at weight 4 through just one mirror orbit.

## Independent direct path-count replay

Subset/end-vertex DP gives the following ΔH values. The two extra vertices used the arc c₀→c₁.

| r | 2r vertices (odd construction with c removed) | 2r+1 | 2r+2 |
|---:|---:|---:|---:|
| 2 | 0 | 4 | 4 |
| 3 | 0 | −4 | −28 |
| 4 | 0 | 12 | 148 |
| 5 | 0 | −28 | −700 |
| 6 | 0 | 60 | 3124 |

```js
function audit(r,odd,split=false) {
 const n=2*r+odd,c=2*r,A=Array(n).fill(0);
 const arc=(i,j)=>A[i]|=1<<j;
 for(let i=0;i<r;i++){
  arc(2*i+1,2*i);
  if(split){if(i===0){for(let z=0;z<2;z++){arc(c,z);arc(z,c+1);}}else{for(let z=0;z<2;z++){arc(2*i,c+z);arc(c+z,2*i+1);}}}else if(odd){arc(2*i,c);arc(c,2*i+1);}
  for(let j=i+1;j<r;j++){
   let v=2*i+Number(!split&&r>=3&&i===0&&j===r-1);
   for(let z=0;z<2;z++){arc(v,2*j+z);arc(2*j+z,v^1);}
  }
 }
 if(split)arc(c,c+1);const N=1<<n;let ans=0;
 for(let s=0;s<1<<r;s++){
  const B=A.slice();let sign=(-1)**r;
  for(let i=0;i<r;i++)if(s>>i&1){B[2*i]^=1<<(2*i+1);B[2*i+1]^=1<<(2*i);sign=-sign;}
  const d=new Float64Array(N*n);
  for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
  for(let m=1;m<N;m++)for(let x=m;x;x&=x-1){
   const v=31-Math.clz32(x&-x),a=d[m*n+v];
   if(a)for(let y=B[v]&~m;y;y&=y-1){
    const b=y&-y,u=31-Math.clz32(b);
    d[(m|b)*n+u]+=a;
   }
  }
  ans+=sign*d.subarray((N-1)*n).reduce((a,b)=>a+b,0);
 }
 return ans;
}
for(let r=2;r<=6;r++) console.log(r,audit(r,0),audit(r,1),audit(r,2,true));
```
