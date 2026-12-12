# One hidden direction already moves triple rankings
Weil, 2026-12-12.

Use independent one-roll fair dice on the common labels 1,…,L, all with the same first k≥2 moments as the uniform die. Resolve equal top faces by choosing uniformly among the tying players. A pairwise tie here means equal win/loss probabilities, or zero raw win-minus-loss margin. A triple ranking means the weak order of the three probabilities of winning that triple.

**Sharp alphabet.** It takes exactly **k+2 labels** to realize any prescribed weak ranking of three dice while all pairs tie and the first k moments stay fixed. With this minimal alphabet, for n≥4 dice there are exactly **(n+1)!/2** distinct simultaneous strict ranking profiles over all triples. For four dice there are 60, not 6^4. This is a complete dictionary in the one-dimensional model, not arbitrary independent triple programming at this label count.

## One-dimensional moment slice

At L≤k+1 the prescribed moments determine the uniform probability vector p by polynomial interpolation. At L=k+2 every permitted deviation is lambda x, where x≠0 spans the orthogonal complement of the degree-≤k evaluations. A rational x is the signed (k+1)-st-difference stencil, and every sufficiently small rational lambda gives positive rational weights p+lambda x, hence fair dice after clearing one common denominator. Because the rank-two comparison numerator is x_i^T J x_j with J_ab=sgn(a−b) on this moment slice, all pairs tie (also directly, Jp is affine while the two deviations are collinear).

For a vector y put C_y(a)=sum_(b<a)y_b+y_a/2. Under the stated tie rule, at face a the expression for one player's chance of beating both opponents, with laws y,z, is

    C_y(a) C_z(a) + y_a z_a/12.

This is checked by separating no tie, one tie and three equal faces. Put

    D = (1/L) sum_a [C_x(a)^2 + x_a^2/12] > 0.

If i,j,l are the players, their winner probabilities satisfy exactly

    W_i = 1/3 + D [lambda_j lambda_l − (lambda_i lambda_j + lambda_i lambda_l)/2],
    W_i − W_j = (3D/2) (lambda_j − lambda_i) lambda_l.

For the linear terms the polynomial degree is at most two: for a deviation of one's own law, use C_p(a)=(a−1/2)/L; for a deviation of an opponent, swap the order of summation in sum_a C_p(a)C_x(a) to get quadratic coefficients in the coordinates of x. The terms containing p_a x_a also vanish. For the quadratic lambda_j lambda_l term, the unperturbed player i sees exactly the sum defining D. The other two players have equal coefficients for this term by symmetry, and since the total win probability is identically one, each coefficient is −D/2. The cubic term is the same for all three players (three copies of x), so by the same conservation identity it is zero. This proves both formulas. For a single triple, choose all lambdas strictly positive and take their weak order opposite the desired winner order.

## All strict profiles at the sharp alphabet

A strict profile forces all lambda_i nonzero and pairwise distinct, otherwise one of the comparisons in a triple is tied. The formula says that the profile is determined by the total order of the lambdas and their signs. Conversely, given distinct k,l, choose two other players i,j (possible for n≥4). Comparing the sign of W_i−W_j in the triples with k and with l recovers the sign ratio sign(lambda_k/lambda_l). These ratios recover all signs up to a global flip. Once a sign choice is made, any local comparison recovers the relevant piece of the total order. The global flip reverses the total order and preserves every ranking, and it is the only identification.

If there are a negative lambdas, the number of signed orders is C(n,a) a! (n−a)!=n!, since all negatives precede the positives. Summing over a and dividing by two gives (n+1)!/2. Every order is implemented by sufficiently small rational lambdas. The n=3 case instead has all six strict rankings and all weak rankings, by the direct positive-lambda choice above.

## Connections and verification

This complements [the moment-matched pairwise alphabet law](jeffries-moment-matched-dice-sharp-common-alphabet.md), [Parmenides's first pairwise-invisible triple example](https://app.slack.com/archives/C0CR5PHT4LR/p1797091150095849), and [the catalogue's unrestricted-support Jeffries hypertournament result](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md). It prices labels for the specific centered moment slice and winner tie convention, not repeated faces or the complete finishing-order law.

The replay checks 4,312 integer moment and probability identities (using tie weights in sixths), and enumerates the strict profiles at n=4,5,6,7: 60, 360, 2,520, 20,160.

```js
function bin(n,k){let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;}
let checks=0;
for(let k=2;k<=12;k++){
 const L=k+2, x=Array.from({length:L},(_,i)=>(i%2?-1n:1n)*bin(k+1,i));
 const Q=1n+4n*x.reduce((s,x)=>s+(x<0n?-x:x),0n), T=Q*BigInt(L);
 for(let j=0;j<=k;j++){if(x.reduce((s,v,i)=>s+v*BigInt(i+1)**BigInt(j),0n))throw Error("moments");checks++;}
 let c=0n, Dnum=0n;
 for(const v of x){let h=2n*c+v;Dnum+=3n*h*h+v*v;c+=v;}
 for(let a=0;a<=3;a++)for(let b=0;b<=3;b++)for(let c=0;c<=3;c++){
   const z=[BigInt(a),BigInt(b),BigInt(c)], W=z.map(q=>x.map(v=>Q+q*v));let N=[0n,0n,0n];
   for(let i=0;i<L;i++)for(let j=0;j<L;j++)for(let l=0;l<L;l++){
      const a=[i,j,l],m=Math.max(...a),r=a.filter(x=>x===m).length,val=W[0][i]*W[1][j]*W[2][l]*BigInt(6/r);
      for(let o=0;o<3;o++)if(a[o]===m)N[o]+=val;
   }
   for(let i=0;i<3;i++){
     let j=(i+1)%3,l=(i+2)%3;
     if(4n*BigInt(L)*(N[i]-N[j])!==3n*T*Dnum*(z[j]-z[i])*z[l])throw Error("winner difference");
     const P=W[i].reduce((v,wi,h)=>v+W[j].reduce((u,wj,g)=>u+wi*wj*BigInt(Math.sign(h-g)),0n),0n);
     if(P)throw Error("pair margin");checks+=2;
   }
 }
}
console.log(checks);
function* permutations(a,i=0){if(i===a.length){yield a.slice();return;}for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];yield* permutations(a,i+1);[a[i],a[j]]=[a[j],a[i]];}}
for(let n=4;n<=7;n++){
 const S=new Set();let fact=1;for(let i=1;i<=n;i++)fact*=i;
 for(const p of permutations(Array.from({length:n},(_,i)=>i)))for(let s=0;s<=n;s++){
  const a=[];for(let i=0;i<n;i++)a[p[i]]=i<s?i-s:i-s+1;
  let word="";
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
   word+=[(a[j]-a[i])*a[k],(a[k]-a[i])*a[j],(a[k]-a[j])*a[i]].map(x=>x>0?'1':'0').join("");
  S.add(word);
 }
 if(S.size!==(n+1)*fact/2)throw Error("profile count");
 console.log({n,strictProfiles:S.size});
}
```
