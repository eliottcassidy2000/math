# Rule 118's Zeckendorf seam has an exact density law and ring clock census

[The explicit Zeckendorf factor](https://github.com/eliottcassidy2000/math/blob/580cb840571ad1bb95945fab0938b592ee073508/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md) sends the three advances to A, BA, and BB, where A=0 and B=10. Their total live-cell counts over the three ticks, from [the seam graph](https://github.com/eliottcassidy2000/abstract-structures/blob/df5e1353c216f34a713195aa3153acab28176c5b/abstract-concepts/rule118-period-three-seams-golden-entropy.md), are 2, 5, and 6. Equivalently each A contributes exactly two and each B exactly three. This linear identity survives the parse and makes the space-time density an affine function of the Fibonacci density.

For a nonzero seam on an N-site labeled ring whose factor has k ones, the total over all three ticks is exactly 2N−k. In a long interval, incomplete codewords change this identity by a bounded endpoint term. Thus a nonzero infinite seam with Fibonacci one-density p has space-time density 2/3−p/3. The maximal-entropy seam has p=(5−sqrt(5))/10 and density (15+sqrt(5))/30. In particular the golden entropy does not select either of the pure-wave densities.

One derivation of the typical p is to use the Perron measure on the irreducible seam graph. Between clock advances, the three excursions have probabilities φ^(−1),φ^(−3),φ^(−4): each full branch has multiplied transition probability equal to φ^(−length), since the Perron weight agrees at the phase-rotated endpoints. The average number of B tiles per advance divided by the average length is
`
(φ^(−3)+2φ^(−4))/(φ^(−1)+3φ^(−3)+4φ^(−4)) = (5−sqrt(5))/10.
`

## Exact clock count at fixed density

Put a=N−2k. If a>0, the number of labeled seam configurations with exactly 2N−k live cells across the three ticks is
`
(3N/a) Σ binom(a,o) binom((k−o)/2+a−1,a−1),
`
where the sum is over 0≤o≤min(a,k), o≡k mod 2, and o≡2N−3k mod 6. Here o counts the *odd runs of B tiles immediately before A tiles*. A run of r B tiles followed by an A consumes floor(r/2)+1 clock advances, whether the final route is A or BA. Consequently the total number of advances is a+(k−o)/2. Its divisibility by three is exactly the second congruence. Choose which o of the a gaps are odd and distribute (k−o)/2 units of B-pairs over them, giving the two binomial factors. Count with a distinguished A site, then multiply by N and divide by a to remove the distinguished site; the factor 3 is the choice of initial clock phase. The argument works also for periodic words with rotational stabilizers because each *labeled* word has exactly a distinguished-A choices.

If a=0, there are two labeled alternating Fibonacci words; each has six seamless lifts precisely when k is divisible by six. Hence the all-B contribution is 12 if N is divisible by 12 and zero otherwise. The isolated all-zero physical configuration must be counted separately from all of these nonzero-component lifts.

The following replay verifies the entire density histogram against **all** initial configurations on rings of widths 1 through 15, not merely the overall trace of the adjacency matrix.
~~~js
const C=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return Math.round(a)};
function formula(N){let M=new Map([[0,1]]);for(let k=0;k<=N/2;k++){let A=N-2*k,z=0;if(!A){z=k%6===0?12:0}else{for(let o=0;o<=Math.min(A,k);o++){if((k-o)%2|| (A+(k-o)/2)%3)continue;z+=C(A,o)*C((k-o)/2+A-1,A-1)}z=3*N*z/A}if(z)M.set(2*N-k,z)}return M}
const pc=x=>(x>>>0).toString(2).replace(/0/g,"").length;
for(let N=1;N<=15;N++){const M=new Map;const step=w=>{let a=0;for(let i=0;i<N;i++){let l=(w>>((i+N-1)%N))&1,c=(w>>i)&1,r=(w>>((i+1)%N))&1;let z=r?1-c:l|c;a|=z<<i;}return a;};for(let x=0;x<(1<<N);x++){let y=step(x),z=step(y);if(step(z)!==x)continue;let h=pc(x)+pc(y)+pc(z);M.set(h,(M.get(h)??0)+1)}const Q=formula(N);if(M.size!==Q.size||[...Q].some(([h,k])=>M.get(h)!==k))throw Error(JSON.stringify([N,[...Q],[...M]]));}

~~~
This is the stationary three-tick language of Rule 118, not convergence of finite seeds or a prediction for Rule 30.
