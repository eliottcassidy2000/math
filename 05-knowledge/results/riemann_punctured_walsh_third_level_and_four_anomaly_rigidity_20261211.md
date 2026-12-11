# The third punctured-Walsh level and four-anomaly rigidity

2026-12-11. In the [bent relay optimum](riemann_even_dimensional_linear_cut_relay_bent_exact_fractional_cost_20261211.md), write N=2^d, s=√N for even d and let D=(N−1)s−Σ_(a≠0)|W_f(a)|. Beyond the [first nonbent level](gauss_punctured_walsh_exact_second_best_bent_flip_20261211.md), the next distinct deficit is **2s+2** for every even d≥6. Its functions are exactly the unique one-bit flips of bent functions that **increase** absolute DC. In even d≥8 the whole range D≤3s−2 consists only of bent functions and the two one-bit flip types. This includes the four-anomaly boundary beyond the earlier strict fewer-than-four argument.

## The energy and the divided-digit criterion

Use the preceding note's forcing criterion for an odd integer-valued vector: if its Walsh values are divisible by 2^j but not all by 2^(j+1), with j<log₂ s, their squared magnitude-deviation energy from s is at least 2^(j+1)N. The divided digit mod 2 has polynomial degree at most j−1 and therefore the required support size. For the Boolean f itself Parseval gives
    E = Σ_a (|W_f(a)|−s)² = 2N+2sD−2s|W_f(0)|.

For even sign parity, all W_f are divisible by four. In either range under consideration (d≥8 with D≤3s−2, or d=6 with D≤2s+2), E<8N, so iterating the criterion makes the spectrum divisible by s. The only positive allowed deficits are D=s or 2s. With z_a=|W_f(a)|/s, Parseval gives
    z_0² + Σ_(a≠0) z_a(z_a−1) = 1+D/s.
At D=s the DC magnitude is zero; at D=2s it is s. In either case there is exactly one magnitude 2s, three zeros, and otherwise magnitude s. Round W_f/s to signs, selecting the free signs at zeros to have even parity. The error vector has four nonzero entries of magnitude one, so its transform is bounded by four with energy 4N. The rounded sign vector therefore also has Walsh magnitude-deviation energy at most 4N around s, and even parity forces its Walsh values to be divisible by s as well. The error transform would be divisible by s and bounded by four, impossible. Thus an even-parity split in range must be bent.

## Odd parity and the four anomalies

For odd parity all W_f are 2 mod 4, and their mod-eight residues are 2h(a), with an affine character h(a)=τ(−1)^(a·x₀), by the divided digit mod-eight argument. Subtract 2h, giving W' which is divisible by eight and is the transform of the odd vector f'=f−2τ·1_(x₀). Write g_a=sign W_f(a). The multiple of eight d'_a=W'(a)−s g_a satisfies (d'_a+2h(a))²≥4+(d'_a)²/2. Hence the magnitude-deviation energy of W' is at most 2(E−4N). In both ranges this is below 16N, so W' is divisible by s (at d=6 the starting eight already equals s).

Write W'(a)=s(g_a+v_a), where v_a is integral. Then
    E−4N = Σ_a (s²v_a²+4s v_a h(a)) ≥ (s²−4s) Σ_a v_a².
When s≥16 and D≤3s−2, the bound E≤8N−8s gives Σ v_a²≤4. At d=6 and D≤2s+2 we instead have E≤6N, still giving the same bound. If v_a≠0, the relation W_f=W'+2h means W' cannot have sign opposite to g_a unless it is zero. There are now only the following Parseval possibilities.

* If all v_a vanish, W' is bent and its inverse f' is Boolean (otherwise its norm would exceed N).
* If |v_a|≤1 everywhere, the anomalous magnitudes of W' are zero or 2s. If f' is Boolean, the only nonempty norm-preserving pattern in at most four places is one double and three zeros. Round W'/s to signs with even parity, choosing the signs at zeros accordingly. Exactly as above the error transform has energy 4N and magnitude ≤4; forcing makes it divisible by s, a contradiction.
* If f' is not Boolean, its sole exceptional entry is −3τ at x₀. The spectrum must gain 8N in squared norm. With unit anomalies this forces three doubles and one zero. The four unit anomalies obey Σ_anomaly v_a h(a)≤−2 from the energy bound and its even parity. Thus at least two of the three doubles have v_a=−h(a). Upon rounding W'/s to an even-parity sign vector, its error ε is −g_a on the doubles and a free sign on the zero. Therefore W_ε(x₀)=uτ with 0≤u≤4. Its transform has squared norm 4N; the energy of the rounded sign spectrum relative to magnitude s is exactly 8N−4su, since the exceptional entry −3sτ is shifted toward zero by uτ. If u>0, this is less than 8N. If u=0, the energy is exactly 8N but x₀ alone contributes 4N at a coefficient divisible by eight. Failure of eight-divisibility would require a disjoint 8N contribution by the divided-digit lemma. In either case the rounded spectrum is divisible by eight and then by s. This is impossible since its difference from s f' is the nonzero error transform of magnitude at most four.
* The alternative with a single |v_a|=2 makes W' have one triple magnitude, forcing f' non-Boolean by the norm. It is impossible at d=6 in the stated range, since its cost E−4N is at least 4N−8s>2N. In the larger-dimensional range its cost is at least 4N−8s, and equality must hold, so v_a h(a)=−2. Rounding the triple to its sign gives error 2h at that coordinate. Its Walsh image at x₀ is 2τ, again shifting −3sτ toward zero. The same rounded energy argument gives 8N−8s<8N, then the same divisibility contradiction.

The only possible correction is therefore bent. Restoring the removed character in physical space is a single bit flip. The two deficits are 2s−2 and 2s+2 according as the flip decreases or increases the absolute DC, by the first-level computation. The bent parent is unique since two distinct bent spectra differ by 2s somewhere, but flipping at most two input bits changes every coefficient by at most four. There are (N−s)/2 DC-increasing flips per bent parent. On the relay board this tier loses s+1 sites relative to optimum.

At d=4 the third distinct deficit is also 10, but the classification has an exception: the exact scan gives 18,816 functions there, of which 5,376 are DC-increasing bent flips. At d=2 the third distinct deficit is 6 with two functions. These are finite checks, not used for the d≥6 proof.

## Finite replay

```js
function walsh(v){const a=v.slice();for(let h=1;h<a.length;h*=2)for(let i=0;i<a.length;i+=2*h)for(let j=i;j<i+h;j++){const x=a[j],y=a[j+h];a[j]=x+y;a[j+h]=x-y;}return a;}
for(const d of [2,4]){
 const n=2**d,h=Math.sqrt(n),M=(n-1)*h,cnt=new Map(),bent=[];
 for(let m=0;m<2**n;m++){
  const f=Array.from({length:n},(_,x)=>1-2*(m>>x&1)),w=walsh(f),v=M-w.slice(1).reduce((s,a)=>s+Math.abs(a),0);
  if(!v)bent.push([m,w[0]]);cnt.set(v,(cnt.get(v)||0)+1);
 }
 const up=new Set();
 for(const [m,w] of bent)for(let i=0;i<n;i++)if((1-2*(m>>i&1))*w<0)up.add(m^(1<<i));
 const A=[...cnt].sort((a,b)=>a[0]-b[0]);
 if(d===4&&(A[2][0]!==10||A[2][1]!==18816||up.size!==5376))throw Error('d4');
 console.log(d,A.slice(0,3),up.size);
}
```
