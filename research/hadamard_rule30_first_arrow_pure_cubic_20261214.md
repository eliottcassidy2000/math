# The first weighted Rule 30 time arrow is a pure cubic

For the [fair-input speed-one Rule 30 flip process](https://github.com/eliottcassidy2000/math/commit/fa8284ab1b37573b902b24572aaa352f1bc59f0c), let P be the first four output bits' law and P^R its reversal. All one- and two-site marginals agree between P and P^R. Write z_i=(-1)^bit_i for positions i=0,1,2,3. The entire signed probability mass difference is
     
    (P-P^R)(z) = z_0 z_3 (z_2-z_1)/512.

In particular no linear or pair-only projection detects the first weighted arrow. The two middle sites are distinguished only if both end sites are marked. This is a literal rank-one factorization across the end marks and the middle pair, not an identification of the automaton with a tournament. The reuse from the [atlas's observation/gluing criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md) is to price the first surviving mixed direction, not infer it from pair counts.

## Exact replay over 256 equally likely seeds

With the moving-tail update U(x)=x XOR ((x>>1) OR (x>>2)), the flip is one iff the lowest two bits are not both zero. Four reads depend on eight bits. Iterate U on x=0,...,255, recording the four bits in time order (first bit most significant). The exact counts in lexicographic order are

    1,3,3,9,4,16,0,28,3,9,17,19,8,20,28,88.

Reversal and subtraction give the formula directly. A replay is:
```js
const c=Array(16).fill(0);
for(let a=0;a<256;a++){
 let x=a,w=0;
 for(let t=0;t<4;t++){w=2*w+Number((x&3)!==0);x^=(x>>>1)|(x>>>2)}
 c[w]++;
}
const z=(w,i)=>1-2*((w>>(3-i))&1);
for(let w=0;w<16;w++){
 let rev=0;
 for(let j=0;j<4;j++)rev=2*rev+((w>>j)&1);
 if(2*(c[w]-c[rev])!==z(w,0)*z(w,3)*(z(w,2)-z(w,1)))throw Error(w);
}
```

## Exact noise law, and its sampling price

Pass each report independently through a symmetric bit channel of crossover eta, writing lambda=1-2eta. Noise multiplies every degree-k Walsh character by lambda^k; it commutes with reversal. The two four-read laws therefore have total variation exactly |lambda|^3/64. For equal prior probabilities, one four-read observation has optimal direction success 1/2+|lambda|^3/128. The distinguishing signed statistic is the product of the two end signs times the difference of the middle signs, with the channel sign taken into account.

For n independent four-read reports, fixed orientation error below 1/3 requires and suffices n=Theta(|lambda|^(-6)) as |lambda| tends to zero. Sufficiency uses the mean gap of the bounded signed statistic and Chebyshev. Necessity follows because every cell mass stays bounded below near lambda=0, and the chi-square divergence of a single report is O(lambda^6); tensorization gives 1+chi-square multiplicative and total variation is bounded by one half its square root. This is separate from finite-hidden-state rank and from the infinite-horizon fixed-seed question.
