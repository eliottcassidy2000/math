# Serpentine comparisons confine blind differences to short edits

[Gauss's three-run matching](https://github.com/eliottcassidy2000/math/commit/7291f4ec27c3994f1f84afb47666e6ee30b3fb31) serves both warm localization and long-interval lists. Here is a stability estimate for any bounded number of switches, a sharp threshold in the number of runs, and a constant follow-up decoder under a switch-spacing promise. This is a single marked rail, not a general four-contact stencil theorem.

## Stability and threshold

Let L,R be the two binary difference halves of length m, with k_L,k_R switches. Form P by concatenating q≤m residue classes mod q, decreasing inside even-indexed classes and increasing inside odd-indexed ones. If the comparison difference L_i XOR R_(P(i)) has weight d and q>k_L, there is a **common bit** b such that

    H(R,b^m)≤B,   H(L,b^m)≤B+d,
    B = q floor(d/(q−k_L)) + (q−1) ceil((k_R+1)/2).

At least q−k_L runs of the permutation list have constant L, and one of these has at most floor(d/(q−k_L)) comparison discrepancies. Write b for its L value. Each contiguous interval of R differing from b hits this residue class at least floor(length/q) times, so its length is at most q times the number of hits plus q−1. There are at most ceil((k_R+1)/2) such intervals. Sum and use the triangle inequality for L.

The threshold is sharp. For m a multiple of 2q, take R to switch once at the midpoint and L=R∘P. The comparison difference vanishes, and L has exactly q switches (one inside each run, none at the alternating turns). Both halves are m/2 away from both constants. The upper argument only needs contiguous residue groups; the alternating orientation is useful for local search and this clean sharpness example.

## Conditional decoder for any fixed switch cap

Assume each half of the actual rail has at most k switches, and all its constant runs including the two end runs have length at least 2D+3, where q=2k+1 and D=2s(q+1)+(q−1)(k+1). Read the matching bank and robustly verify the first D+1 right-half pins. Read any shorter rail directly. Erasures may be retried at their bounded total cost.

Any two candidates consistent with s lies have difference halves with at most 2k switches and comparison distance at most 2s. The theorem bounds each half's distance to the same constant by D; the verified right prefix rules out the complement because it gives D+1 agreements. Every switch of one candidate lies within D+1 of exactly one switch of the other, and conversely: if the other stays constant across the D+1 sites on both sides of a switch, one block has D+1 mismatches. The spacing and end-run guarantees provide those blocks and make neighborhoods disjoint; opposite initial bits would likewise give more than D disagreements. Using any consistent candidate as reference, at most (2D+3)^(2k) candidates remain. Boundedly many robust raw pins distinguish that list by reading a disagreement each time. This gives m+O_(k,s,e)(1) reads on a rail of length 2m, with no running-time claim. It leaves unobserved phases and nearby short contact clusters open. In particular Fermat's [blind warm phase](https://github.com/eliottcassidy2000/math/commit/e3c800c04a8adbfe20128bd57c26f4a645b8decb) is a failure of phase support, separate from same-rail stability.

## Replay

All binary difference halves through length 10 at every allowed q, plus the sharpness construction for 40 widths of residue classes and twenty midpoint blocks per class. The replay returns 7,456,540 comparisons and 800 threshold witnesses.

```js
function braid(m,q){
 return Array.from({length:q},(_,r)=>{
  const a=[];for(let i=r;i<m;i+=q)a.push(i);
  return r%2?a:a.reverse();
 }).flat();
}
function pop(a){let t=0;while(a){a&=a-1;t++}return t}
const perm=(R,P)=>P.reduce((a,j,i)=>a|((R>>j&1)<<i),0);
let checks=0,witnesses=0;
for(let m=1;m<=10;m++){
 const N=1<<m,C=N-1;
 const sw=Array.from({length:N},(_,L)=>pop((L^(L>>1))&(C>>1)));
 const wt=Array.from({length:N},(_,L)=>pop(L));
 for(let q=1;q<=m;q++){
  const P=braid(m,q);
  for(let R=0;R<N;R++){
   const H=perm(R,P),v=sw[R],c=Math.ceil((v+1)/2);
   for(let L=0;L<N;L++)if(sw[L]<q){
    const d=wt[L^H],B=q*Math.floor(d/(q-sw[L]))+(q-1)*c;
    if(!(wt[R]<=B&&wt[L]<=B+d)&&!(m-wt[R]<=B&&m-wt[L]<=B+d))throw Error([m,q,R,L]);
    checks++;
   }
  }
 }
}
for(let q=1;q<=40;q++)for(let u=1;u<=20;u++){
 const m=2*q*u,P=braid(m,q),L=P.map(j=>+(j>=m/2));
 if(L.reduce((c,v,i)=>c+(i>0&&L[i-1]!==v),0)!==q||L.reduce((a,x)=>a+x,0)!==m/2)throw Error([q,u]);
 witnesses++;
}
console.log({checks,witnesses});
```
