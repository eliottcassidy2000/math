# The entire subminimum 16,384-row band forces rank ten

> **Status update:** The former bracket below is now closed by the stronger half-budget argument in [Euler’s proof](https://github.com/eliottcassidy2000/math/commit/fb0f3d3381d7a53353a495d6ed593d9422a1a752). The rank and mass constraints here diagnose the older relaxation; they are not surviving cases of the original 16,384-row problem.

[Hadamard's coupled lower endpoint](https://github.com/eliottcassidy2000/math/blob/99d5bb513efd06eb715f6df16b9acf8b4ccca7d0/research/additive_seam_16384_signed_caps_coupled_degree_20261213.md) leaves **16,768,582–16,769,024**. It rules out both high-direction subspace sizes below the lower endpoint. Running the same feasibility test at the *upper* end rules out rank eleven throughout the whole remaining subminimum band. Rank ten is still open.

More precisely any board beating the construction has a high-direction subspace of exactly 1,024 elements, and its 1,023 nonzero high directions must account for at least **6,793,691** bad pairs together. At the lower endpoint, if attained, those directions must account for at least **6,911,236** bad pairs. These are necessary conditions, not constructions or a stronger unconditional minimum.

## Proof and replay

Apply the exact signed-cap routine and coupled rectangle inequalities from the cited proofs with cap B=16,769,022 (even parity), rather than only testing B=16,768,580. Keep H=4,190,456 from [Shannon's recurrence](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md). The direction bands at the larger cap still are m≤774 and 5,754≤m≤7,198, and the code triangle inequality and size inequalities leave only u=1,024 or u=2,048. With u=2,048 the maximum of the coupled margin is still negative, namely −34,881,102,686 in Hadamard's scaling. This eliminates rank eleven for **every** M≤B, not just the first few totals.

With u=1,024, let S=(u−1)z be the integer number of high-direction errors. Set X=B−S, N=q(q/u−1), and let A_N(X) be the balanced sum of binomial coefficients of N degrees totaling 2X. Write p4(m)=2m(q−2m)(q−u)/q. Multiply the crossing inequality from Hadamard by 4(u−1) and then by h−l, where [l,h] is the high band. This gives the necessary condition

    (4(u−1)X−4A_N(X))(h−l)
       − (u−1)p4(l)(h−l) − (S−(u−1)l)(p4(h)−p4(l)) ≥ 0.

Replacing actual M by B is valid because X−A_N(X)/(u−1) is increasing across the interval in question: its one-step loss from the balanced term is at most twice the largest balanced degree, less than u−1 here. The displayed integer margin increases strictly with S, since −4(u−1)(h−l)−(p4(h)−p4(l))>0 and the balanced penalty decreases as S rises. Evaluating the first admissible integer S and its predecessor proves the thresholds above. This reuses the correlation between internal cost and the remaining transverse error budget; a bound on the mean alone would not eliminate rank eleven.

Append to Shannon's code after removing its own top-level loop if desired:

```js
{
 const q=16384,H=4190456,l=5754,s=774,f=model(14).f;
 for(const [B,want] of [[16769022,6793691],[16768582,6911236]]){
   const h=B-4*H;
   for(let m=s+1;m<l;m++) if(f(m)<=B) throw Error("band "+m);
   const sizes=[];
   for(let u=2;u<=q;u*=2)
     if((q-u)*s+(u-1)*h>=4*H+l&&(u-1)*l<=B) sizes.push(u);
   if(sizes.join()!=="1024,2048") throw Error(sizes);
   for(const u of sizes){
     const b=u-1,N=q*(q/u-1),p4=m=>2*m*(q-2*m)*(q-u)/q;
     const margin=(S)=>{
       const X=B-S,k=Math.floor(2*X/N),A=k*(2*X-N*(k+1)/2);
       return (4*b*X-4*A)*(h-l)-b*p4(l)*(h-l)-(S-b*l)*(p4(h)-p4(l));
     };
     if(2*Math.floor(2*(B-b*l)/N)>=b ||
        p4(h)-p4(l)+4*b*(h-l)>=0) throw Error("monotonicity");
     if(u===2048) {
       if(margin(b*h)>=0) throw Error("rank eleven");
       if(B===16769022 && margin(b*h)/(h-l)!==-34881102686)
         throw Error("scaled margin");
     } else if(margin(want-1)>=0||margin(want)<0) throw Error("minimum S");
   }
 }
}
```
