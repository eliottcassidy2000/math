# Appending a full Pascal block gives a sharp 7b/4 wheel cutoff

**Proved for a synthetic, fixed-ratio three-block family.** Let b=2k be dyadic, b≥16. Set C=K=S and concatenate the alternating mask on letter 1, the full mask on letter 5, and the full mask on letter 2. The gaps are (2S,S)^k, (6S)^b, (3S)^b. The least positive S making all 3b+1 addresses jointly admissible is the product of every prime p≤7b/4+1 except 3. At b=8 the exact list is 2,5,7,11,13,17. The third block leaves the original first hit at depth b unchanged, but fills wheels that were previously open.

Source: [the two-block fixed-ratio theorem](https://github.com/eliottcassidy2000/math/blob/aecec2bb469aea08a631fe8e21dd0874fe72a951/research/gilbreath-mixed-pascal-seam-exact-all-prime-wheel-scale.md). As with the [archive's marked boundary comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/b9b807aeadd9e8467a415899faeeccbba413aeda/abstract-concepts/pascal-mixed-basis-boundary-masking-rectangle.md), preserve the boundary coordinate before replacing a tape with a shorter observable. Here the wheel needs the third block's translated metric offsets while the first hit does not.

## Exact wheel proof

At S=1 the 2-wheel fills, the 3-wheel does not (the alternating block visits 0,2, and both other blocks are constant mod 3), and the middle block fills each prime from 5 through b+1. For larger primes shift the first seam to zero and divide by 3. The four pieces of the residue set are
```
[-k,0], [r-k,r-1], {0,2,…,4k}, [4k,6k],  where r=2/3 mod p.
```
The two left intervals come from even/odd sites of the alternating block. The third mask contributes the ordinary interval rather than an even progression: its normalized step is one.

For b+1<p≤3k, the even progression misses only odds from 4k−p+2 through p−2. The interval [4k,6k] shifted by −p covers them. For 3k<p≤7k/2+1, this same shifted interval and [-k,0] leave only possible odds from 6k−p+2 through p−k−2, an empty list in this range.

Conversely if 7k/2+1<p≤5k+1, the odd u=p−k−2 is missing: u≤4k−1, u+p>4k, u>6k−p, and it is below the negative tail. Also r−1≤(2p−1)/3<u because p>3k+5 for k≥8. Any part of [r−k,r−1] wrapping around zero is in the negative tail. For 5k+1<p≤6k+1, use the witness 2k+1 when p≡1 mod 3 (r−1≤2k), or k+1 when p≡2 mod 3 (r−k>k+1); these odd witnesses are above 6k−p, below the negative tail, and are not reached by the even progression. Beyond 6k+1 cardinality suffices. Scaling by a unit permutes a wheel, while scaling by p collapses it. This gives necessity and sufficiency of the product; CRT chooses the common origin.

## Free ratio at width eight

Keep these three masks and letters. For positive even C,K with 3∤C, the first left-edge value exceeding C+K is at depth 8 iff C<3K, as seen by the exact first nine reads (C+K,K,0,0,0,0,0,0,4K). The sharp largest gap for a jointly admissible tuple in this family is **2310**, attained only at (C,K)=(560,350). The common start 25273 works. Compare fixed ratio at this width: 6·170170=1021020, and the prior variable-ratio two-block optimum was 210. No claim about consecutive primes or a first hit at the second seam.

```js
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
function offsets(b,C,K){
  let a=[0];
  for(let j=0;j<3*b;j++)a.push(a.at(-1)+C+K*(j<b?(j%2?0:1):j<2*b?5:2));
  return a;
}
for(let b=8;b<=4096;b*=2){
  const a=offsets(b,1,1);
  for(let p=2;p<=3*b+1;p++)if(prime(p)){
    const hit=new Set(a.map(x=>x%p)).size===p;
    if(hit!==(p!==3&&p<=(b===8?17:7*b/4+1)))throw Error([b,p,hit]);
  }
}
const P=[2,3,5,7,11,13,17,19,23], out=[];
for(let cap=2;cap<=2310;cap+=2)for(let K=2;5*K<cap;K+=2){
  const C=cap-5*K;
  if(C%3===0||C>=3*K)continue;
  const a=offsets(8,C,K);
  if(P.every(p=>new Set(a.map(x=>x%p)).size<p))out.push([cap,C,K]);
}
if(JSON.stringify(out)!=='[[2310,560,350]]')throw Error(out);
if(P.some(p=>offsets(8,560,350).some(x=>(x+25273)%p===0)))throw Error('origin');
```
