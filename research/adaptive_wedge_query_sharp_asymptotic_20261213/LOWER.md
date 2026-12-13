# The vanishing relative premium is at least order k^(3/2)

Companion to the [all-policy upper bound](README.md). For every n ≥ k+1 a single simple adaptive policy improves on the fixed star by
$$
 \frac12\sum_{s=0}^{k-3}(k-2-s)\,2^{-s}\binom{s}{\lfloor s/2\rfloor}
 = \frac23\sqrt{\frac2\pi}\,k^{3/2}+O(k).
$$
Thus the absolute adaptive improvement diverges at least at this rate, while the ratio still tends to one.

## A hub that hands off at zero

Start with any comparison and one endpoint as hub. At each later step read between the current hub and a fresh vertex. If the hub's score would hit zero, designate the newly introduced vertex as the next hub. The new vertex then has absolute score one. No query is repeated, and k+1 vertices suffice, exactly as for a fixed star.

After t ≥ 1 reads let X_t be the absolute score of the active hub. Its next fresh-edge query gains X_t² in squared posterior increment for W. Conditional on the transcript, the next inward/outward sign is fair. Thus X₁=1, and from x≥2 go to x−1 or x+1 with equal probabilities; from one go to one or two with equal probabilities. In particular,
$$
 \mathbb E X_{t+1}^2=\mathbb E X_t^2+1+\tfrac12\Pr(X_t=1).
$$
Subtract one from the state. Iterating Y↦max(0,Y+ε) shows that X_t−1 is the maximum of the reversed partial sums of t−1 independent fair signs, including zero. Their distribution is the maximum of an ordinary t−1 step simple random walk. A walk stays nonpositive for s steps with probability p_s=2^(-s) binom(s,floor(s/2)): reflecting at the first visit to 1 gives a difference of adjacent binomial counts for each admissible endpoint and the sum telescopes. The exact lower bound follows by summing the drift identity. Central-binomial asymptotics give p_s=√(2/π)s^(-1/2)+O(s^(-3/2)) for positive s. The weighted sum has leading coefficient 2√(2/π)/3, by integrating (1-u)/√u from zero to one and multiplying by one half; the discretization and binomial-error contributions are O(k).

This is a lower bound for the optimal *wedge* premium, not a claim that the reflected-hub policy is itself optimal or that the same second-order premium holds for the full Hamilton count.

## Exact replay

The following compares the reflected-walk recurrence and the binomial expression, with exact integer path counts:
~~~js
let q=[1n];
const sum=a=>a.reduce((u,v)=>u+v,0n);
let basis=1n;
for(let s=0;s<=80;s++){
 let central=1n; const r=Math.floor(s/2);
 for(let j=1;j<=r;j++)central=central*BigInt(s-j+1)/BigInt(j);
 if(q[0]!==central||sum(q)!==basis)throw Error('walk count '+s);
 const next=Array(q.length+1).fill(0n);
 q.forEach((w,i)=>{next[Math.max(0,i-1)]+=w;next[i+1]+=w});
 q=next; basis*=2n;
}
console.log('reflected hub: binomial return checked through 80 steps');
~~~
