# Exact finite one-batch, two-batch and feedback deadlines on a hidden ring

In the [cycle signed-port model](https://github.com/eliottcassidy2000/math/blob/809dcb0bbaf24c3a10f1c6e4ff6b00ac38ca46b3/research/heraclitus_squared_score_cycle_signed_port_threshold_20261213.md), building on [Euler's two-batch chain threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797125568957549), the minimum 95%-success budgets on the named 27-cycle are respectively **26, 22, 20** for one batch, two batches, and full feedback. These are minimax probabilities of *exact identification* from joint laws, with an explicit fail output when still ambiguous, not probabilities of lucky guessing or empirical measurement. Deterministic exact guarantee needs 26 even with feedback.

**One batch.** If m names stay unsigned then they must constitute an independent set. The probability at a uniform subset is n·binom(n−m,m)/[(n−m)·binom(n,m)] (count ones separated by at least one signed site, rooting at a signed site). Under a uniform hidden ordering, every first batch of the same size gets the same probability. On 27 sites, leaving two unsigned succeeds with 24/26 probability while leaving one succeeds surely.

**Two batches.** Fix total budget q, and write m=n−q. For a first batch of size k≥2, distinguish a first signed name and read the gaps going in either fixed latent direction around the ring. Their sizes are uniform weak compositions of n−k into k parts: for a uniform hidden cyclic order the k−1 other signed positions are a uniform subset of n−1 positions. The orientation/root is irrelevant to the symmetric optimization. Given the gap sets, each internal ordering remains independent and uniform. If a gap of size h will keep l unsigned names, the choices for those positions are uniform among binom(h,l), of which binom(h−l+1,l) avoid adjacency. Hence the optimal conditional success is the maximum over allocations l_i summing to m of the product of these ratios. A finite dynamic program gets it exactly. Average over compositions and maximize over k; k≤1 supplies no feedback and reduces to one batch. For a general randomized policy this prior-average upper bounds the worst-case success, and random relabeling makes the prior-optimal policy attain it on each hidden ring.

At q=21 the optimum is 30871942061/32534376875 ≈0.9489022, and at q=22 it is 258179038311/260275015000 ≈0.9919471; both choose k=13 first. Thus 22 is sharp at 95%. The [full-feedback cyclic peak law](https://github.com/eliottcassidy2000/math/blob/809dcb0bbaf24c3a10f1c6e4ff6b00ac38ca46b3/research/heraclitus_squared_score_cycle_signed_port_threshold_20261213.md#exact-deadline-probabilities-on-a-ring) gives 92.0151% at q=19 and 99.0695% at q=20.

Replay, exact integer fractions:

```js
const optimal = (n,q)=>{
const choose=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
const fact=[1n];for(let i=1;i<=n;i++)fact[i]=fact[i-1]*BigInt(i);
const gc=(a,b)=>{while(b){const c=a%b;a=b;b=c;}return a;};
const m=n-q, T=[];
for(let h=0;h<=n;h++)T.push(Array.from({length:Math.min(m,Math.ceil(h/2))+1},(_,l)=>[choose(h-l+1,l),choose(h,l)]));
const add=([a,b],[c,d])=>{const x=a*d+b*c,y=b*d,g=gc(x,y);return [x/g,y/g];};
let best=[BigInt(n)*choose(n-m,m),BigInt(n-m)*choose(n,m),0];
for(let k=2;k<=q;k++){
 const total=choose(n-1,k-1);let sum=[0n,1n];
 function par(h,g,v){
  if(!g){if(h)return;
   let p=Array.from({length:m+1},()=>[0n,1n]);p[0]=[1n,1n];let mult=fact[k];
   for(let i=0,j;i<v.length;i=j){j=i+1;while(v[j]===v[i])j++;mult/=fact[j-i];}
   for(const a of v){
    let b=Array.from({length:m+1},()=>[0n,1n]);for(let l=0;l<=m;l++)if(p[l][0])for(let j=0;j<T[a].length&&j+l<=m;j++){
      const [x,y]=T[a][j],c=p[l][0]*x,d=p[l][1]*y,o=b[l+j];if(c*o[1]>o[0]*d)b[l+j]=[c,d];
    }p=b;
   }
   sum=add(sum,[mult*p[m][0],p[m][1]]);return;
  }
  for(let a=v.at(-1)??0;a*g<=h;a++)par(h-a,g-1,[...v,a]);
 }
 par(n-k,k,[]);const [a,b]=sum;
 if(a*best[1]>best[0]*b*total)best=[a,b*total,k];
}
const g=gc(best[0],best[1]);return [String(best[0]/g),String(best[1]/g),best[2],Number(best[0])/Number(best[1])];
};
for(const q of [21,22]) {
  const [a,b,k,p]=optimal(27,q);
  if((100n*BigInt(a)>=95n*BigInt(b))!==(q===22)) throw Error("wrong cutoff");
  console.log({q,a,b,k,p});
}
```
