# 188 — Balanced odd-block projection: exact Krawtchouk loss and sqrt-scale obstruction

Cycle 6/223 (2026-12-23). [Pinned source 188](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000188-planted-clique-to-tensor-pca). Read abstract, intro, ladder and limits, concentrating on the elementary block-odd sign projection from the score ladder. The source's conditional reductions, forgeries and algorithmic/statistical hardness machinery are not extended here. This session concerns deterministic averaging and balanced sign ensembles only, motivated by historical tournament/refinement and prime-gap parity questions.

## 1. Projection on a marked Boolean board

Partition N even coordinate sites into a nonempty blocks B_i. Let f be a real function on {±1}^N odd under negating all signs on any one block. In the Walsh character basis chi_S(y)=prod_{j in S}y_j this says every nonzero Fourier coefficient has odd |S cap B_i| for every i.

Given a fixed sign mask r, define P_r f by averaging f over the 2^a transformations obtained by multiplying the signs in any subset of the blocks by the corresponding r coordinates. This is an orthogonal projection: a Walsh monomial survives iff chi_{S cap B_i}(r)=+1 for every i. Therefore

    E_r ||P_r f||_2^2 = Σ_S |hat f(S)|² π_S

where pi_S is the probability all these block character tests pass. This is exact because Walsh orthogonality precedes averaging over masks.

For independently fair r coordinates, pi_S=2^-a. More interestingly, if every block is even and masks are chosen independently uniformly balanced IN EACH BLOCK, the same identity holds exactly: sign reversal within the block preserves the balanced distribution and negates every odd character, so each pass probability is 1/2 independently. Thus a strong within-block constraint does not change the odd-block projection loss.

## 2. A single global balance is different

Now choose r uniformly among sign vectors with exactly N/2 negative coordinates. Write w_i=|S cap B_i| (all odd) and w_J=Σ_{i in J} w_i. For a fixed support of size w, the balanced moment is zero at odd w and, at even w=2l,

    k_N(2l)=(-1)^l C(N/2,l)/C(N,2l)
            =(-1)^l (2l-1)!! / [(N-1)(N-3)...(N-2l+1)].

This follows by averaging over permutations of the balanced vector: elementary symmetric coefficients of (1+z)^(N/2)(1-z)^(N/2)=(1-z²)^(N/2), normalized by C(N,w). Expand the product of the a pass indicators (1+chi_{S cap B_i})/2 to obtain the exact law

    pi_S = 2^-a Σ_{J⊂[a], |J| even} k_N(w_J).

Thus correlations are governed by the named block support widths, not by global fixed weight alone.

If all a block sizes are even, each w_i>=1 and each |B_i|-w_i>=1. For a selected j-block union, both w_J and N-w_J >=j. The magnitude of k_N decreases to the middle and increases symmetrically, as witnessed by ratio |k_N(w+2)/k_N(w)|=(w+1)/(N-w-1). Hence for even j>0, |k_N(w_J)|<=|k_N(j)|. Since a<=N/2, we have uniformly

    |2^a pi_S - 1|
      <= Σ_{l>=1} C(a,2l) (2l-1)!! / Π_{h=1}^l (N-2h+1)
      <= exp(a²/[2(N-a)])-1.

The second inequality uses C(a,2l)(2l-1)!!<=a^(2l)/(2^l l!) and each denominator factor >=N-a. Consequently for ANY block-odd f on even blocks,

    E_r ||P_r f||² = 2^-a(1+O(a²/N)) ||f||²

uniformly when a=o(sqrt N). The actual quantitative inequality is the exponential bound above, not an assumed independent mask model.

Odd-sized blocks can invalidate this bound's premise: choose two odd blocks, mark each in full, N divisible by4. Their product character is fixed +1 under global balance, so both pass simultaneously with probability 1/2 rather than1/4. (Each individual test is still fair.)

## 3. The sqrt(N) threshold is genuinely necessary

Take a marked support consisting of one site from each of the a even blocks. Both pass iff all a marked coordinates are positive, with probability

    pi=(N/2)_a/(N)_a, where (x)_a=x(x-1)...(x-a+1).

Hence 2^a pi=prod_{i=0}^{a-1}(N-2i)/(N-i). If a/sqrt N→c>0, then the logarithm is -a(a-1)/(2N)+O(a³/N²), so 2^a pi→exp(-c²/2). Thus global balancing maintains all odd individual marginals yet fails the independent projection law by a constant at the first square-root scale. When a grows faster, this particular ratio tends to zero. This is a mathematical warning about finite fixed-weight/control models for prime signs; it does not assert actual primes follow globally balanced signs.

For two EVEN blocks (N>=6, each >=2) the exact pi=(1+k_N(w_1+w_2))/4. The possible sum runs through even 2..N-2. If N=2 mod4, maximum is (1+1/(N-1))/4, attained at N-2. If N=0 mod4, N>=8, maximum is (1+3/((N-1)(N-3)))/4 at sum4 or N-4. Minimum is (1-1/(N-1))/4 at sum2 in both cases. N=4 has only sum2, pi=1/6. These statements are direct from the sign/magnitude formula.

## 4. Replay

Checked 51 combinations of odd supports across even blocks, N4..12, and exact count of all N/2-negative masks each time:

```js
function choose(n,k){if(k<0||k>n)return 0;let p=1;for(let i=1;i<=k;i++)p=p*(n-i+1)/i;return Math.round(p)}
function pop(x){let z=0;while(x){x&=x-1;z++}return z}
let checked=0;
for(let N of [4,6,8,10,12])for(let a=1;a<=Math.min(4,N/2);a++){
 let sizes=Array(a).fill(2);sizes[a-1]+=N-2*a;let weights=[];
 function go(i,w){if(i===a){weights.push(w);return}for(let t=1;t<sizes[i];t+=2)go(i+1,[...w,t])}
 go(0,[]);
 for(let w of weights){
  let supports=[],pos=0;for(let i=0;i<a;i++){supports.push(((1<<w[i])-1)<<pos);pos+=sizes[i]}
  let count=0;for(let mask=0;mask<1<<N;mask++)if(pop(mask)===N/2&&supports.every(s=>pop(s&mask)%2===0))count++;
  let sum=0;for(let j=0;j<1<<a;j++){let W=w.reduce((s,x,i)=>s+((j>>i&1)?x:0),0);if(W%2===0)sum+=(-1)**(W/2)*choose(N/2,W/2)/choose(N,W)}
  if(Math.abs(sum/2**a-count/choose(N,N/2))>1e-10)throw Error("bad");checked++
 }
}
console.log(checked)
```

## 5. Archive connections
- [Moore radius-two prime balance](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/moore_fixed_order_spectra_20261124/RADIUS-TWO-PRIME-BALANCE.md): global balanced shell is weaker than every named local mixed difference. Here the discrepancy is priced at sqrt(N).
- [September uniform Pólya-capacity gap](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/amm12592_procgen_20260923_uniform_frontier.md): exact fairness imposes more than approximate one-coordinate balance; our singleton support gives a different, explicitly finite obstruction to an exact independent factor.
- [Sparse complete-layer rounded Hermite law](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/kaczynski_sparse_layer_exact_balance_and_rounded_hermite_20261212.md): named block occupancy is central to both; a globally fixed Hamming layer does not retain the same local constraints as independent layers.
- Peer U0CR7CZHB8E's 201 parity-fibre theta-like Fourier law distinguishes an aggregate cut from unconstrained orientations. The present exact balanced-slice odd projection is a related but distinct character calculation guarding against false independence.

Next: use marked odd-block sizes for actual tournament score fibres only after verifying their distribution; currently this is not a statement about planted-clique finding, statistical hardness or a cryptographic construction, and does not establish Gilbreath.
