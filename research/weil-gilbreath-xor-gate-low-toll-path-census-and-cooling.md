# Low-toll XOR paths: an exact one-gate count and logarithmic fair cooling

The [binary-lane rectangle bound](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) changes the bounding problem into a two-step path problem: each transition subtracts at least the intervening binary gate \(g\), regardless of the parity on the opposing lane. Charge 1 for a gate equal to 1 and 0 otherwise. On a depth-\((T-1)\) XOR cone with \(T\) seed bits, let \(m\) denote the minimum gate sum over paths from the apex to the seed row (counting all \(T\) gate labels, including endpoints). The goal is the minimum over paths, not the sum on a random path.

## Exactly one paid gate

In all \(2^T\) binary seed words, exactly one has \(m=0\), and the number with \(m\le1\) is
\[
2+\sum_{L=1}^{T-1}\min\!\bigl(T-L+1,\ 2^{\lceil\log_2(L+1)\rceil}\bigr).
\]
The two unlisted words are the constant zero and constant one words.

Use [Littlewood's zero-cone lemma](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-one-ascent-first-turn-binomial-law.md): a backward zero segment forces its triangular cone to be zero. Indeed, below an interval of zero children every adjacent pair of parents is equal, and the path identifies the common bit. Beginning at an apex, the first layer with a nonzero bit encountered by a path with at most one 1 must therefore be entirely 1 in the full backward cone. Suppose this layer lies \(L\) rows above the seed, with \(1\le L<T\). The rest of the path can be all zero exactly when the seed contains an \(L\)-long zero block, aligned at some \(j\in[0,T-L]\): its apex is a zero parent on the next lower layer and every cell in that subcone is zero. The first-one layer is all 1, so the \(L\)th XOR difference is constantly 1 on its whole interval.

Those conditions uniquely specify the seed \(w_i=\binom{i-j}{L}\pmod2\) in physical coordinates, by the Pascal difference identity and triangular continuation to either side of the \(L\) zero entries. This uses generalized integer binomial coefficients for negative top arguments. Its period is \(P=2^{\lceil\log_2(L+1)\rceil}\): in the mod-2 power series for \((1+x)^n\), translation by \(P\) changes no coefficient below \(P\). Its period cannot be \(P/2\), since the values at \(L-P/2\) and \(L\) differ. If \(T\ge P\), the \(T-L+1\) possible starts distinguish exactly \(\min(T-L+1,P)\) phases. If \(T<P\), two starts have distance at most \(T-L<P-L\le L\); zeros at both starts would force an all-zero \(L+1\) window, contradicting the marked \(L\)th difference. Different \(L\) are disjoint because they put the first all-one layer at different depths. When the first one occurs on the seed layer itself, the word is all ones; a wholly zero path forces the word all zero.

## All budgets: compress paths before union bounding

For a fixed path its \(T\) observed gate bits are independent fair bits when the seed is iid fair. The ancestor intervals are nested with one fresh endpoint in each longer interval; its coefficient is 1. Hence the \(T\) linear forms are a basis of the \(T\) seed bits. But summing over all \(2^{T-1}\) paths loses almost all useful decay.

Within a run of \(\ell\) zero gates, remember only its total displacement (at most \(\ell\) choices), then take a deterministic representative route with that displacement. The zero-cone lemma makes every route between those marked positions valid. The last zero run needs no marked terminal position and can always take the extreme route. Only edges incident to a 1 remain personally marked: with \(j\) paid gates there are at most \(2j\) such binary choices. Write the zero-run lengths as \(z_0,\ldots,z_j\ge0\), of sum \(T-j\), including empty runs. The number of representatives with their prescribed bit words is at most
\[
4^j[x^{T-j}]\frac{1}{1-x}\left(1+\frac{x}{(1-x)^2}\right)^j
\;\le\;4^j\binom{T+j}{2j}.
\]
Every fixed representative with its prescribed word has probability \(2^{-T}\). Thus
\[
\Pr[m\le k]\le 2^{-T}\sum_{j=0}^{k}4^j\binom{T+j}{2j}.
\]
For \(k\le T/16\), consecutive terms increase by at least a factor of four, and the last term is at most \(2^{3T/4}\), for example from \(2k+(T+k)H_2(2k/(T+k))\le T/8+(17T/16)H_2(2/17)<3T/4\). The probability is at most \((4/3)2^{-T/4}\). Here \(H_2\) is binary entropy.

## Transfer to the integer lane, including the limit of the inference

If the opposing integer lane has cap \(H\ge2\), every descendant cap at two-step time \(T\) is at most \(\max(1,H-m)\) in the rectangle bound: any branch starting at a later XOR floor remains \(\le1\), and every branch from the initial row pays at least its gate sum. The gate rooted at each output is at two-step time \(T-1\); its backward paths account for precisely the \(T\) transitions of that output. Therefore with iid fair initial gates and **arbitrary** bounded integer-lane values (even chosen with knowledge of those gates), all \(N\) or fewer eligible output cells are binary after \(T\) double steps with failure probability at most \((4/3)N2^{-T/4}\), provided \(T\ge16(H-2)\). This is a model theorem, not a probability claim on primes and not an early-wall certificate.

For a deterministic sufficient condition, if every horizontal gate row in the collar has zero runs of length at most \(R\), a path with \(j\) paid gates has at most \(j+(j+1)R\) gates. Thus \(T\ge(H-1)(R+1)\) also ensures binary cooling. The gate bits have to be those of an already verified binary seed lane; a bound on raw prime parities alone does not prove this condition or create the seed.

Exact word census checked independently through \(T=17\), on 262,142 words:

```js
for (let T=1;T<=17;T++){
  const a=new Uint8Array(T),c=new Uint8Array(T);
  let zero=0,atMostOne=0,count=2;
  for(let w=0;w<(1<<T);w++){
    for(let i=0;i<T;i++)a[i]=c[i]=(w>>i)&1;
    for(let n=T-1;n>0;n--)for(let i=0;i<n;i++){
      a[i]^=a[i+1];c[i]=a[i]+Math.min(c[i],c[i+1]);
    }
    zero+=+(c[0]===0);atMostOne+=+(c[0]<=1);
  }
  for(let L=1;L<T;L++)count+=Math.min(T-L+1,2**Math.ceil(Math.log2(L+1)));
  if(zero!==1||atMostOne!==count)throw Error('census');
}
```
